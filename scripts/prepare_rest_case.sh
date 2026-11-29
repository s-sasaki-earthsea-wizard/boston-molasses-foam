#!/usr/bin/env bash
# -----------------------------------------------------------------------------
# prepare_rest_case.sh - set up a flat molasses layer at rest on the ground
#
# Usage:
#   [REST_DY1=dy] [REST_DEPTH=h] [END_TIME=t] [WRITE_INTERVAL=dt] \
#   [GROUND=granite] [GROUND_T=T] scripts/prepare_rest_case.sh DST [VARIANT]
#
#   DST       case directory to write (created; its results are left alone)
#   VARIANT   molasses viscosity: low, central (default) or high
#   REST_DY1  height of the first cell at the bottom [m] (default 1e-3, at
#             most 0.05, the cell size away from the bottom)
#   REST_DEPTH  depth of the layer [m] (default 0.6, below 0.9), moved to the
#             nearest face of the uniform cells above the graded ones
#   END_TIME, WRITE_INTERVAL  run time and output interval [s] (600, 10)
#   GROUND, GROUND_T  bottom of T, as in set_step.sh (default granite at
#             274.15 K), recorded in DST/GROUND for post/rest_layer.py
#
# The case is verification/rest-layer/ (one column of cells, a layer under
# air, closed sides) with the numerics of case/ (fvSchemes, fvSolution,
# controlDict) and the Step 5 molasses set by set_step.sh (SET_DOMAIN=no).
# The layer starts at the initial liquid temperature on a bottom held at
# the contact temperature, so its temperature follows the erfc profile of
# a half-space until the conduction length nears the depth of the layer.
# -----------------------------------------------------------------------------
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
TEMPLATE="${ROOT_DIR}/verification/rest-layer"

usage() {
    sed -n '3,24p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'
    exit "${1:-0}"
}

[[ "${1:-}" == "-h" || "${1:-}" == "--help" ]] && usage 0
[[ $# -ge 1 && $# -le 2 ]] || usage 1

DST="$1"
VARIANT="${2:-central}"
REST_DY1="${REST_DY1:-1e-3}"
REST_DEPTH="${REST_DEPTH:-0.6}"
END_TIME="${END_TIME:-600}"
WRITE_INTERVAL="${WRITE_INTERVAL:-10}"
GROUND="${GROUND:-granite}"
GROUND_T="${GROUND_T:-274.15}"  # the default of set_step.sh

# Column height, cell size away from the bottom and growth ratio near it
HEIGHT=1
DY_BULK=0.05
GROWTH=1.2

number_re='^[0-9]*\.?[0-9]+([eE][-+]?[0-9]+)?$'
for name in REST_DY1 REST_DEPTH END_TIME WRITE_INTERVAL; do
    value="${!name}"
    if [[ ! "${value}" =~ ${number_re} ]] || awk -v v="${value}" 'BEGIN { exit !(v <= 0) }'; then
        echo "Error: ${name} must be a positive number (got '${value}')" >&2
        exit 1
    fi
done
if awk -v d="${REST_DEPTH}" -v h="${HEIGHT}" 'BEGIN { exit !(d >= 0.9 * h) }'; then
    echo "Error: REST_DEPTH must be below $(awk -v h="${HEIGHT}" 'BEGIN { print 0.9 * h }') m (got ${REST_DEPTH})" >&2
    exit 1
fi
if awk -v d="${REST_DY1}" -v b="${DY_BULK}" 'BEGIN { exit !(d > b) }'; then
    echo "Error: REST_DY1 must not exceed ${DY_BULK} m, the cell size away from the bottom (got ${REST_DY1})" >&2
    exit 1
fi
if [[ -d "${DST}" && ! -d "${DST}/system" && -n "$(ls -A "${DST}")" ]]; then
    echo "Error: '${DST}' exists and is not a case directory" >&2
    exit 1
fi

# Graded section: n cells from REST_DY1 growing by GROWTH while below DY_BULK;
# then uniform cells to HEIGHT (all uniform when REST_DY1 is DY_BULK). The
# surface of the layer goes to the face of the uniform cells nearest
# REST_DEPTH, k cells above the graded ones; it needs 1 <= k <= nb - 1 (one
# uniform cell of liquid at least, one cell of air at least).
read -r N_A L_A RATIO_A N_B DY_U K DEPTH < <(awk -v dy1="${REST_DY1}" -v dyb="${DY_BULK}" -v r="${GROWTH}" \
    -v h="${HEIGHT}" -v d="${REST_DEPTH}" 'BEGIN {
        n = 0; la = 0; w = dy1
        while (w < dyb * (1 - 1e-12)) { la += w; w *= r; n++ }
        if (n == 0) { nb = int(h / dy1 + 0.5); dyu = h / nb; la = 0 }
        else { nb = int((h - la) / dyb + 0.5); dyu = (h - la) / nb }
        x = (d - la) / dyu + 0.5
        k = (x < 0 ? -1 : int(x))
        printf "%d %.12g %.12g %d %.12g %d %.12g\n", n, la, (n > 0 ? r ^ (n - 1) : 1), nb, dyu, k, la + k * dyu
    }')
if [[ "${K}" -lt 1 ]]; then
    read -r MIN_DEPTH GRADED < <(awk -v la="${L_A}" -v u="${DY_U}" 'BEGIN { printf "%.6g %.4g\n", la + 0.5 * u, la }')
    echo "Error: REST_DEPTH must be at least ${MIN_DEPTH} m with REST_DY1=${REST_DY1}: the surface goes to a" \
         "face of the uniform cells, one cell at least above the graded ones, which end at ${GRADED} m" \
         "(got ${REST_DEPTH})" >&2
    exit 1
fi
# Not reached with the bounds above (REST_DY1 <= DY_BULK, REST_DEPTH < 0.9 HEIGHT);
# kept for other values of HEIGHT and DY_BULK
if [[ "${K}" -gt $((N_B - 1)) ]]; then
    echo "Error: REST_DEPTH=${REST_DEPTH} leaves no cell of air above the layer (surface at ${DEPTH} m)" >&2
    exit 1
fi
if [[ "${N_A}" -eq 0 ]]; then
    CELLS_Y="${N_B}"
    GRADING_Y=1
else
    CELLS_Y=$((N_A + N_B))
    GRADING_Y="((${L_A} ${N_A} ${RATIO_A}) ($(awk -v h="${HEIGHT}" -v la="${L_A}" 'BEGIN { printf "%.12g", h - la }') ${N_B} 1))"
fi

# set_key <file> <key> <value>: replace the value of the one top-level line
# "key value;", keeping the trailing comment
set_key() {
    local file="$1" key="$2" value="$3" hits
    hits="$(grep -c -E "^${key}[[:space:]]+[^;]*;" "${file}" || true)"
    if [[ "${hits}" != 1 ]]; then
        echo "Error: '${key}' found ${hits} times in ${file}, expected once" >&2
        exit 1
    fi
    sed -i -E "s|^(${key}[[:space:]]+)[^;]*;|\1${value};|" "${file}"
}

echo "Preparing the rest layer in ${DST}"
mkdir -p "${DST}/system" "${DST}/constant"
rm -rf "${DST}/0.orig"
cp -rp "${TEMPLATE}/0.orig" "${DST}/"
cp -p "${TEMPLATE}/system/blockMeshDict" "${TEMPLATE}/system/setFieldsDict" "${DST}/system/"
cp -p "${ROOT_DIR}/case/system/controlDict" "${ROOT_DIR}/case/system/fvSchemes" \
    "${ROOT_DIR}/case/system/fvSolution" "${DST}/system/"
cp -p "${ROOT_DIR}/case/constant/g" "${ROOT_DIR}/case/constant/transportProperties" "${DST}/constant/"

# The last pressure corrector of case/ often stops after 0 iterations, its
# initial residual being below the tolerance (1e-7). On cells of 1 mm the
# flux imbalance it leaves piles up in alpha: at rest, alpha reached 1.81
# near the bottom in 600 s (1.16 without the energy equation). One iteration
# at least removes it (alpha stays in [0, 1]) at no cost in one column.
if ! awk '
    /^[ \t]*p_rghFinal[ \t]*$/ { inside = 1 }
    inside && /^[ \t]*relTol[ \t]+0;/ { print; print "        minIter         1;"; hits++; inside = 0; next }
    { print }
    END { exit (hits == 1 ? 0 : 1) }
' "${DST}/system/fvSolution" > "${DST}/system/fvSolution.new"; then
    echo "Error: p_rghFinal/relTol not found once in ${DST}/system/fvSolution" >&2
    rm -f "${DST}/system/fvSolution.new"
    exit 1
fi
mv "${DST}/system/fvSolution.new" "${DST}/system/fvSolution"

set_key "${DST}/system/blockMeshDict" cellsY "${CELLS_Y}"
set_key "${DST}/system/blockMeshDict" gradingY "${GRADING_Y}"
set_key "${DST}/system/setFieldsDict" layerDepth "${DEPTH}"
set_key "${DST}/system/controlDict" endTime "${END_TIME}"
set_key "${DST}/system/controlDict" writeInterval "${WRITE_INTERVAL}"

GROUND="${GROUND}" GROUND_T="${GROUND_T}" SET_DOMAIN=no bash "${SCRIPT_DIR}/set_step.sh" 5 "${DST}" "${VARIANT}"

# Ground under the layer, for the outputs of post/rest_layer.py (0.orig/T
# holds only the contact temperature)
if [[ "${GROUND}" == none ]]; then
    echo none > "${DST}/GROUND"
else
    echo "${GROUND} ${GROUND_T}" > "${DST}/GROUND"
fi

# Stamps of make/case.mk: the copied inputs keep their timestamps, which can
# be older than a mesh or 0/ made from other inputs
rm -f "${DST}/constant/polyMesh/.stamp" "${DST}/0/.stamp"

# Revision of the inputs, for the outputs of post/rest_layer.py
git -C "${ROOT_DIR}" describe --always --dirty --abbrev=7 > "${DST}/REVISION" 2>/dev/null \
    || echo unknown > "${DST}/REVISION"

printf '  %-22s %s\n' \
    "first cell [m]"       "${REST_DY1}" \
    "cells (y)"            "${CELLS_Y}" \
    "y grading"            "${GRADING_Y}" \
    "layer depth [m]"      "${DEPTH}" \
    "endTime [s]"          "${END_TIME}" \
    "writeInterval [s]"    "${WRITE_INTERVAL}"
