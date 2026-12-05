# Rectangular permutation reconstruction

Computational companion to *Sharp bounds and error-correcting designs for nonadaptive reconstruction of permutations by rectangle counts*, Antonio Clim. Version 1.0.0.

The problem concerns deterministic nonadaptive counts in ordinary axis-parallel rectangles of permutation matrices with known margins. The code covers the noiseless constructions and the robust designs, restricted-cut characterisation, cut witnesses and two decoders. The arbitrary-order theorems are established by the proofs in the associated article; finite tests corroborate the constructions and check the computer-assisted finite result.

## Contents

- `noiseless/`: exact preserved evidence component, with its own closed manifest, original experiment identifiers and read-only verifier. Its earlier title and version refer to that component, not a separate public release.
- `robust/code/`: robust constructions, decoders, direct tests and alternative Boolean formulation.
- `robust/results/`: deterministic reference outputs, counterexamples and the three rooted CNF instances. All bounded nine-query Z3 attempts were UNKNOWN; no independent DRAT/LRAT certificate was obtained.
- `tables/`: the three current tables in editable CSV and LaTeX.
- `PROVENANCE.json`, `LICENSE_MAP.json`: file-level provenance and licence scope.

## Reproduce

Use Python 3.11 or later with NumPy and assertions enabled. The full exact search also requires GCC with C++17 and `__uint128_t` (Linux or WSL recommended). Optional historical exploratory scripts may require SciPy and Z3. The root verifier does not need Z3 or internet access. From the extracted root or a clean checkout:

```sh
python -B verify_review.py --integrity-only
python -B verify_review.py
python -B verify_review.py --full
```

The first checks both inventories, the licence coverage, the source hashes and exact regeneration of the three CNF inputs. The second additionally executes all five deterministic robust/structural test scripts and the noiseless direct-count verifier. `--full` additionally recompiles and executes the hardened exact C++ search (three roots). All scientific test outputs are compared to retained receipts. The verifier ignores only root Git metadata and writes no files into the distribution. No network, external data or private archive is required. Do not use Python `-O`.

The exact value at order five is computer-assisted: the original exact searches share branching infrastructure and the hardened full-mask search is repeatable. A new CNF encoding has been regenerated but not independently certified UNSAT. The ten-query witness is retained. The nonidentifying odd-order, mixed-design and local-cycle examples, bounded and inconclusive searches and decoder-boundary ambiguities are part of the evidence. Finite tests are not formal verification of general theorems or independent human review. They do not enumerate all possible integer corruptions.

Optional historical programs that write outputs must be executed on disposable copies, not on this sealed tree. To generate only the CNF instances without a new solver attempt, use the root verifier. The optional `robust/code/n5_cnf.py` solver path requires a compatible native Z3 library; it is not part of the deterministic replay.

## Cite and reuse

Use `CITATION.cff` and the version-specific archive when citing the materials. See `RIGHTS.md` and `LICENSE_MAP.json` for MIT / CC BY 4.0 scope. No rights over external dependencies are granted. The canonical archive, not a hosting platform's automatically generated source snapshot, is the reference for SHA-256 comparisons.
