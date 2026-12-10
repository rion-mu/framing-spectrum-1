# Framings of a Pair of Livingston's Knots — Computational Supplement

Version **1.0.0**. This repository contains the computational data and
verification scripts for *Framings of a Pair of Livingston's Knots* by
Rion Arai. It is a self-contained supplement for the proof using verified
hyperbolic geometry and finite quotients of the two marked exterior groups.

## Results

The computations establish the marked correspondence between Livingston's
link diagrams and the input triangulations, certify the volume intervals
and cusp slope bounds used in the proof, and enumerate epimorphisms onto
`PSL(2,7)` up to postcomposition by target automorphisms. There is one orbit
(336 epimorphisms) for the K exterior and none for the J exterior. On the K
side, the meridian image has order 7 and the longitude image is its square.
Thus exactly the primitive slopes `(p,q)` satisfying `p + 2q = 0 mod 7`
retain these epimorphisms under Dehn filling. The peripheral basis is
inherited from the ordered link in S^3, not the homological longitude of
the one-cusped exterior.

The exact rational interval comparisons give 249 disjoint pairs and one
overlapping pair, `(n,m) = (0,0)`, in the finite rectangle considered in
the proof. Together with the theoretical arguments in the paper, these
checks establish the claimed framing spectrum.

## Reproduce the computations

The author's successful native run on 9 December 2026 used the following
software in WSL2:

| Software | Version |
| --- | --- |
| SageMath | 10.10 |
| SnapPy | 3.3.2 |
| Python | 3.12.16 |
| Spherogram | 2.4.1 |
| GAP (via SageMath) | 4.15.1 |

Install SnapPy in the SageMath environment. From the repository root, with
that environment active, run:

```sh
sha256sum --strict -c SHA256SUMS.txt
python run_all.py --output-dir reproduction_run
```

For a standalone SageMath installation use `sage -python` in place of
`python`. Do not use `-O` or `PYTHONOPTIMIZE`. The output directory must
not already exist. The runner checks the diagram transcriptions, exact
marked identifications, verified geometry, finite quotients, and the
consistency of the newly computed records. It saves software versions,
source/input hashes, logs, and results. A successful full run ends with:

```text
ALL NATIVE VERIFICATION STEPS PASSED
```

To reproduce just the finite-group calculation:

```sh
python verify_peripheral_sage.py --output-file new_peripheral.json
```

To check the saved reference records using standard Python alone:

```sh
python check_reference_results.py
```

The saved-record check uses exact rational arithmetic and checks recorded
finite-group data for consistency. It does not independently certify
hyperbolicity or rerun the GAP enumeration.

## Repository contents

| Path | Purpose |
| --- | --- |
| `diagram/` | Signed transcriptions of Livingston's first and last diagrams, PD codes, and exact diagram correspondence checks. |
| `inputs/` | Marked input triangulations of the two knot exteriors. |
| `exact_pd_bridge.py` | Exact peripheral-preserving identification of PD-derived and saved exterior triangulations. |
| `verify_geometry.py` | Verified hyperbolic volumes, short slopes, and interval comparisons. |
| `expected_intervals.json` | Rational volume enclosures used in the paper. |
| `verify_peripheral_sage.py` | Exact exterior epimorphism and peripheral-image calculations. |
| `check_reference_results.py` | Consistency checks on saved result records. |
| `run_all.py` | Full native verification runner. |
| `reference_results/` | Reference results, successful triangulations, and complete author reproduction records. |
| `SHA256SUMS.txt` | SHA-256 checksums of the distributed files, excluding the manifest itself. |

## Verification scope and provenance

The proof scripts and inputs are byte-identical to those used in the
successful 9 December 2026 native run. The complete output of that run
is preserved in `reference_results/author_reproduction_2026-12-09/`,
including `run_status.json` with the source/input hashes. The reference
records directly under `reference_results/` are also retained so that
the default saved-record checker works without any path changes.

The original Figure 1 images are not distributed. The transcriptions
must be compared visually with Livingston's original figure. The
program verifies their combinatorial consistency and the marked link
identification conditional on the transcriptions; it does not perform
image recognition. See [diagram/README.md](diagram/README.md) for the
source citation, conventions, and exact verification details.

The proof scripts were developed with the assistance of generative AI
and executed and checked by the author. Citation information is in
`CITATION.cff`; the software license is in `LICENSE`.
