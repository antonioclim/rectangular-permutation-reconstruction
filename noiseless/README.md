# Rectangular permutation reconstruction — reproducibility materials

Computational companion to *Sharp bounds for nonadaptive reconstruction of permutations by rectangle counts* by Antonio Clim. All computational instances are generated from the mathematical model; no external datasets are needed. Version 1.0.0. The associated manuscript is not included in this repository; no journal acceptance or DOI is asserted.

## Scientific coverage

- `small_orders/`: exact small-order enumeration, switch witnesses and bounded numerical searches.
- `construction/`: interval cut criterion, constructions, decoder, exhaustive and stress checks.
- `extensions/`: Cartesian, residual and equality audits, exact order-five input masks and logs; unsuccessful constructions and bounded searches are retained.
- `finite_certificate/`: hardened full-mask C++ search, regression test, direct count audit and original receipts.
- `optional_smt/`: alternative Boolean/cardinality model. The fixed ten-query witness is SAT; the unrestricted nine-query model returned UNKNOWN (30 s timeout), not an UNSAT certificate.
- `tables/`: two editable tables of bounds and finite search counts, in CSV and LaTeX.

The exact result at order five is computer-assisted; the general theorems are supported by the mathematical proofs in the separate manuscript. The two original exact searches share branching infrastructure. Replays are not independent human review or machine-checked general proofs. Failed and inconclusive runs are retained with their original experiment identifiers.

## Reproduction

Use Python 3.11+ with assertions enabled. Quick verification needs only the Python standard library. The full replay needs a C++17 GCC-compatible compiler supporting `__uint128_t`; GCC on Linux or WSL is recommended. NumPy/SciPy are optional dependencies of exploratory historical scripts; the optional SMT script uses a native Z3 shared library on Linux. Versions from the original computations are recorded in the environment receipts; none of those dependencies are bundled.

From the repository root:

```sh
python -B verify_review.py
python -B verify_review.py --full
```

The first command validates the closed byte inventory, regenerates order-five masks, all 200 symmetry actions, the ten-query witness, retained collision controls and finite-bound comparisons. The full command additionally compiles the hardened search and regression test in a temporary directory, runs all three exact representative roots and checks the retained node counts. The verifier ignores only the root Git metadata directory; all tracked files are covered by the manifest except the manifest itself. It does not write into the scientific distribution.

The historical scripts which regenerate or overwrite outputs (including optional SMT and exploratory MILP) must be run on a disposable copy, not on the sealed release checkout. They are not required by the read-only replay. Direct audit without the historical archive is available with `python -B finite_certificate/code/independent_audit.py`. Original experimental identifiers refer to retained evidence, not software release numbers.

## Citation and rights

Use `CITATION.cff` and the version-specific archive when citing the materials. Original source code is MIT; original documentation, generated data, results and tables are CC BY 4.0, as detailed in `RIGHTS.md` and `LICENSE_MAP.json`. No rights over third-party dependencies are granted. A canonical archive, rather than a platform-generated source snapshot, is the reference for cross-platform SHA-256 comparisons.
