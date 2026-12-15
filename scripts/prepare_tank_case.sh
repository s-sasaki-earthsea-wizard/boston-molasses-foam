#!/usr/bin/env bash
# -----------------------------------------------------------------------------
# prepare_tank_case.sh - set up Step 5 with the real tank of 15 January 1919
#
# Usage:
#   [TANK_DY1=dy] [TANK_REFINE_X=n] [END_TIME=t] [WRITE_INTERVAL=dt] \
#   [GROUND=g] [GROUND_T=T] scripts/prepare_tank_case.sh DST GEOMETRY [VARIANT]
#
#   DST       case directory to write (created; its results are left alone),
#             not one of the templates case/, tank/ and tank/wedge/
#   GEOMETRY  wedge: 5 degrees of the cylindrical tank, radial spreading;
#             slice: 2D, as in Step 5, with the radius and depth of the tank
#   VARIANT   molasses viscosity: low, central (default), high or one of the
#             thin variants of set_step.sh (jan-sharp-exp2, jan-sharp-est,
#             jul-bs78, jul-andrade)
#   TANK_DY1  height of the first cell at the bottom [m] (default 0.05, the
#             cell size up to y = 2.5 m, which is also the most; a thinner
#             first cell grows by 1.2 per cell up to 0.05 m)
#   TANK_REFINE_X  whole number that divides the 0.508 m cells along x
#             (default 1)
#   END_TIME, WRITE_INTERVAL  run time and output interval [s] (600, 0.5)
#   GROUND, GROUND_T  bottom of T, as in set_step.sh (default none)
#
# The tank is 90 ft in diameter with 48 ft 10 in of molasses (Engineering
# News-Record, 13 February 1919, p. 353). The case is case/ with the Step 5
# molasses set by set_step.sh (SET_DOMAIN=no), the domain and the liquid
# block set here, and tank/wedge/ in place of the slice's mesh and boundary
# conditions for the wedge. GEOMETRY is recorded in DST/GEOMETRY for post/.
# The inputs are built in a scratch directory and copied to DST only once
# every setting has passed its checks (those of set_step.sh included), so a
# bad setting leaves DST as it was.
# -----------------------------------------------------------------------------
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
TEMPLATE="${ROOT_DIR}/tank"

# shellcheck source=scripts/case_lib.sh
source "${SCRIPT_DIR}/case_lib.sh"

usage() {
    # The header up to its closing rule, without the comment marks
    sed -n '3,/^# ---/p' "${BASH_SOURCE[0]}" | sed '$d; s/^# \{0,1\}//'
    exit "${1:-0}"
}

[[ "${1:-}" == "-h" || "${1:-}" == "--help" ]] && usage 0
[[ $# -ge 2 && $# -le 3 ]] || usage 1

DST="$1"
GEOMETRY="$2"
VARIANT="${3:-central}"
TANK_DY1="${TANK_DY1:-0.05}"
TANK_REFINE_X="${TANK_REFINE_X:-1}"
END_TIME="${END_TIME:-600}"
WRITE_INTERVAL="${WRITE_INTERVAL:-0.5}"
GROUND="${GROUND:-none}"
GROUND_T="${GROUND_T:-274.15}"  # the default of set_step.sh

# Tank: radius 45 ft, molasses 48 ft 10 in deep
RADIUS=13.716
DEPTH=14.8844
# Cells along x: the radius in 27 cells of 0.508 m, then as many as fill the
# domain. The wedge needs 200 m (a radial current covers an area growing with
# the square of its radius), the slice the 400 m of Step 5.
RADIUS_CELLS=27
WEDGE_CELLS=394
SLICE_CELLS=788
# Cells along y: growing by GROWTH from TANK_DY1 at the bottom while below
# DY_BULK, DY_BULK up to Y_BULK, growing to 0.5 m at the top of the molasses
# (63 cells, last/first 10), 0.5 m above it (10 cells)
HEIGHT=20
DY_BULK=0.05
Y_BULK=2.5
GROWTH=1.2
UPPER_CELLS=63
UPPER_RATIO=10
AIR_CELLS=10

case "${GEOMETRY}" in
    wedge) CELLS="${WEDGE_CELLS}" ;;
    slice) CELLS="${SLICE_CELLS}" ;;
    *)
        echo "Error: GEOMETRY must be wedge or slice (got '${GEOMETRY}')" >&2
        exit 1
        ;;
esac
require_positive TANK_DY1 END_TIME WRITE_INTERVAL
if awk -v d="${TANK_DY1}" -v b="${DY_BULK}" 'BEGIN { exit !(d > b) }'; then
    echo "Error: TANK_DY1 must not exceed ${DY_BULK} m, the cell size up to y = ${Y_BULK} m (got ${TANK_DY1})" >&2
    exit 1
fi
if [[ ! "${TANK_REFINE_X}" =~ ^[1-9][0-9]*$ ]]; then
    echo "Error: TANK_REFINE_X must be a whole number >= 1 (got '${TANK_REFINE_X}')" >&2
    exit 1
fi
# A template has a system/ of its own: DST there, or a link to it, would
# delete its 0.orig/ before copying it
for template in "${ROOT_DIR}/case" "${TEMPLATE}" "${TEMPLATE}/wedge"; do
    if [[ "${DST}" -ef "${template}" ]]; then
        echo "Error: '${DST}' is the template ${template#"${ROOT_DIR}/"}/, not a case directory" >&2
        exit 1
    fi
done
if [[ -d "${DST}" && ! -d "${DST}/system" && -n "$(ls -A "${DST}")" ]]; then
    echo "Error: '${DST}' exists and is not a case directory" >&2
    exit 1
fi

LENGTH_X="$(awk -v r="${RADIUS}" -v n="${RADIUS_CELLS}" -v c="${CELLS}" 'BEGIN { printf "%.12g", r / n * c }')"
CELLS_X=$((CELLS * TANK_REFINE_X))

# Graded section at the bottom (none when TANK_DY1 is DY_BULK), then the
# number of DY_BULK cells
read -r N_A L_A RATIO_A N_B L_B < <(awk -v dy1="${TANK_DY1}" -v dyb="${DY_BULK}" -v r="${GROWTH}" \
    -v h="${Y_BULK}" 'BEGIN {
        n = 0; la = 0; w = dy1
        while (w < dyb * (1 - 1e-12)) { la += w; w *= r; n++ }
        nb = int((h - la) / dyb + 0.5)
        printf "%d %.12g %.12g %d %.12g\n", n, la, (n > 0 ? r ^ (n - 1) : 1), nb, h - la
    }')
GRADING_Y="("
[[ "${N_A}" -gt 0 ]] && GRADING_Y+="(${L_A} ${N_A} ${RATIO_A}) "
GRADING_Y+="(${L_B} ${N_B} 1)"
GRADING_Y+=" ($(awk -v a="${DEPTH}" -v b="${Y_BULK}" 'BEGIN { printf "%.12g", a - b }') ${UPPER_CELLS} ${UPPER_RATIO})"
GRADING_Y+=" ($(awk -v a="${HEIGHT}" -v b="${DEPTH}" 'BEGIN { printf "%.12g", a - b }') ${AIR_CELLS} 1))"
CELLS_Y=$((N_A + N_B + UPPER_CELLS + AIR_CELLS))

# Build the inputs in STAGE; set_step.sh checks VARIANT, GROUND and GROUND_T
STAGE="$(mktemp -d "${TMPDIR:-/tmp}/tank-case.XXXXXX")"
trap 'rm -rf "${STAGE}"' EXIT
echo "Preparing the tank (${GEOMETRY}) for ${DST} in ${STAGE}"
mkdir -p "${STAGE}/system" "${STAGE}/constant"
if [[ "${GEOMETRY}" == wedge ]]; then
    cp -rp "${TEMPLATE}/wedge/0.orig" "${STAGE}/"
    cp -p "${TEMPLATE}/wedge/system/blockMeshDict" "${STAGE}/system/"
else
    cp -rp "${ROOT_DIR}/case/0.orig" "${STAGE}/"
    cp -p "${ROOT_DIR}/case/system/blockMeshDict" "${STAGE}/system/"
fi
cp -p "${TEMPLATE}/system/setFieldsDict" "${STAGE}/system/"
cp -p "${ROOT_DIR}/case/system/controlDict" "${ROOT_DIR}/case/system/fvSchemes" \
    "${ROOT_DIR}/case/system/fvSolution" "${STAGE}/system/"
cp -p "${ROOT_DIR}/case/constant/g" "${ROOT_DIR}/case/constant/transportProperties" "${STAGE}/constant/"

set_final_min_iter "${STAGE}/system/fvSolution"

set_key "${STAGE}/system/blockMeshDict" lengthX "${LENGTH_X}"
set_key "${STAGE}/system/blockMeshDict" cellsX "${CELLS_X}"
set_key "${STAGE}/system/blockMeshDict" cellsY "${CELLS_Y}"
set_key "${STAGE}/system/blockMeshDict" gradingY "${GRADING_Y}"
set_key "${STAGE}/system/setFieldsDict" tankRadius "${RADIUS}"
set_key "${STAGE}/system/setFieldsDict" tankDepth "${DEPTH}"
set_key "${STAGE}/system/controlDict" endTime "${END_TIME}"
set_key "${STAGE}/system/controlDict" writeInterval "${WRITE_INTERVAL}"

GROUND="${GROUND}" GROUND_T="${GROUND_T}" SET_DOMAIN=no bash "${SCRIPT_DIR}/set_step.sh" 5 "${STAGE}" "${VARIANT}"

echo "${GEOMETRY}" > "${STAGE}/GEOMETRY"

# Every check passed: copy the inputs, keeping their timestamps
echo "Copying the inputs to ${DST}"
mkdir -p "${DST}/system" "${DST}/constant"
rm -rf "${DST}/0.orig"
cp -rp "${STAGE}/0.orig" "${DST}/"
cp -p "${STAGE}/system/"* "${DST}/system/"
cp -p "${STAGE}/constant/"* "${DST}/constant/"
cp -p "${STAGE}/GEOMETRY" "${DST}/"

# Stamps of make/case.mk: the copied inputs keep their timestamps, which can
# be older than a mesh or 0/ made from other inputs
rm -f "${DST}/constant/polyMesh/.stamp" "${DST}/0/.stamp"

git -C "${ROOT_DIR}" describe --always --dirty --abbrev=7 > "${DST}/REVISION" 2>/dev/null \
    || echo unknown > "${DST}/REVISION"

printf '  %-22s %s\n' \
    "geometry"             "${GEOMETRY}" \
    "tank R, depth [m]"    "${RADIUS}, ${DEPTH}" \
    "domain length [m]"    "${LENGTH_X}" \
    "cells (x, y)"         "${CELLS_X} x ${CELLS_Y}" \
    "first cell [m]"       "${TANK_DY1}" \
    "y grading"            "${GRADING_Y}" \
    "endTime [s]"          "${END_TIME}" \
    "writeInterval [s]"    "${WRITE_INTERVAL}"
