#!/bin/sh
set -eu

script_dir=$(CDPATH='' cd -- "$(dirname -- "$0")" && pwd)
package_root=$(CDPATH='' cd -- "$script_dir/.." && pwd)

required_paths='README.md
LICENSE
LICENSE-DATA.md
CITATION.cff
VERSION
setup_paths.m
experiment_catalog.m
run_experiment.m
run_tests.m
reproduce_scalar_figure.m
reproduce_ks_figure.m
src/SparseIdentification_IntegralForm.m
experiments/PG_Nonconvex_Certified.m
experiments/prox_nonconvex_global.m
experiments/run_lorenz96_sensitivity_studies.m
experiments/penalty_proximal_map_figures.m
experiments/solve_sparse_path.m
tests/test_core_methods.m
tests/test_model_scoring.m
tests/test_scalar_figure_geometry.m
tests/test_experiment_contracts.m
tests/test_smoke_reproduction.m
docs/PAPER_CODE_MAP.md
docs/REPRODUCIBILITY.md'

printf '%s\n' "$required_paths" | while IFS= read -r relative_path
do
    if [ ! -e "$package_root/$relative_path" ]; then
        echo "ERROR: missing required path: $relative_path" >&2
        exit 1
    fi
done

if find "$package_root" -path "$package_root/.git" -prune -o -type l -print | grep -q .; then
    echo "ERROR: symbolic links are not allowed in the package." >&2
    exit 1
fi

if find "$package_root" -path "$package_root/.git" -prune -o -type f \( -name '.DS_Store' -o -name '*.asv' \
        -o -name '*~' -o -name '*.m~' \) -print | grep -q .; then
    echo "ERROR: editor or operating-system residue was found." >&2
    exit 1
fi

if LC_ALL=C grep -R -I -n --exclude-dir='.git' --exclude='check_package.sh' \
        -E '/Users/[^/]+/|[A-Za-z]:\\\\Users\\\\' \
        "$package_root" >/dev/null; then
    echo "ERROR: a machine-specific absolute path was found." >&2
    exit 1
fi

find "$package_root/reference_results" -type f -name '*.mat' -print | \
while IFS= read -r result_file
do
    if strings "$result_file" | LC_ALL=C grep -E '/Users/[^/]+' >/dev/null; then
        echo "ERROR: a machine-specific path was found in a MAT result file." >&2
        exit 1
    fi
done

duplicates=$(find "$package_root" -path "$package_root/.git" -prune -o -type f -print | \
    sed "s#^$package_root/##" | tr '[:upper:]' '[:lower:]' | \
    LC_ALL=C sort | uniq -d)
if [ -n "$duplicates" ]; then
    echo "ERROR: case-insensitive filename collisions were found:" >&2
    echo "$duplicates" >&2
    exit 1
fi

echo "Package structure and portability checks passed."
