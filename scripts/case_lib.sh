# shellcheck shell=bash
# -----------------------------------------------------------------------------
# case_lib.sh - helpers of the prepare_*_case.sh scripts (sourced, not run)
# -----------------------------------------------------------------------------

# set_key <file> <key> <value>
#   Replace the value of the one top-level line "key value;", keeping the
#   trailing comment
set_key() {
    local file="$1" key="$2" value="$3" hits
    hits="$(grep -c -E "^${key}[[:space:]]+[^;]*;" "${file}" || true)"
    if [[ "${hits}" != 1 ]]; then
        echo "Error: '${key}' found ${hits} times in ${file}, expected once" >&2
        exit 1
    fi
    sed -i -E "s|^(${key}[[:space:]]+)[^;]*;|\1${value};|" "${file}"
}

# set_final_min_iter <fvSolution>
#   At least one iteration of the last pressure corrector. That of case/
#   often stops after 0 iterations, its initial residual being below the
#   tolerance (1e-7). On cells of 1 mm the flux imbalance it leaves piles up
#   in alpha: in the rest layer, alpha reached 1.81 near the bottom in 600 s
#   (1.16 without the energy equation). One iteration removes it (alpha
#   stays in [0, 1]) at no cost in one column of cells.
set_final_min_iter() {
    local file="$1"
    if ! awk '
        /^[ \t]*p_rghFinal[ \t]*$/ { inside = 1 }
        inside && /^[ \t]*relTol[ \t]+0;/ { print; print "        minIter         1;"; hits++; inside = 0; next }
        { print }
        END { exit (hits == 1 ? 0 : 1) }
    ' "${file}" > "${file}.new"; then
        echo "Error: p_rghFinal/relTol not found once in ${file}" >&2
        rm -f "${file}.new"
        exit 1
    fi
    mv "${file}.new" "${file}"
}

# require_positive <variable name>...: fail unless each holds a number > 0
require_positive() {
    local name value
    for name in "$@"; do
        value="${!name}"
        if [[ ! "${value}" =~ ^[0-9]*\.?[0-9]+([eE][-+]?[0-9]+)?$ ]] \
            || awk -v v="${value}" 'BEGIN { exit !(v <= 0) }'; then
            echo "Error: ${name} must be a positive number (got '${value}')" >&2
            exit 1
        fi
    done
}
