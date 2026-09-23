# Contributing

Changes should preserve the numerical definitions, random seeds, convergence
indicators, and method-label convention documented in this repository.

Before proposing a change:

1. identify the affected experiment and manuscript result using
   `docs/PAPER_CODE_MAP.md`;
2. write generated artifacts to a new directory and keep `Overwrite=false`;
3. run the smallest relevant check and then `run("run_tests.m")`;
4. run `./tools/check_package.sh`;
5. update documentation when a configuration, metric, dependency, or public
   entry point changes.

Please do not add machine-specific paths, generated caches, downloaded
dependencies, or result files without their configurations and seeds.
