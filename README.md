# Framings of a Pair of Livingston's Knots — Computational Supplement

Version **1.0.1**. This repository contains the computational data and
verification scripts for *Framings of a Pair of Livingston's Knots* by
Rion Arai. It is a self-contained supplement for the proof using verified
hyperbolic geometry and finite quotients of the two marked exterior groups.

## Results

Starting with the PD code of Livingston's first diagram, the computations
check the marked correspondence with the input triangulations, certify the volume intervals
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

The author's successful native run of v1.0.1 on 11 December 2026
(Japan Standard Time; 10 December UTC) used the following software in WSL2:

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
not already exist. The runner checks the first-diagram transcription, exact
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
| `diagram/` | Signed transcription of Livingston's first diagram, PD code, and combinatorial consistency checks. |
| `inputs/` | Marked input triangulations of the two knot exteriors. |
| `exact_pd_bridge.py` | Exact peripheral-preserving identification of PD-derived and saved exterior triangulations. |
| `verify_geometry.py` | Verified hyperbolic volumes, short slopes, and interval comparisons. |
| `expected_intervals.json` | Rational volume enclosures used in the paper. |
| `verify_peripheral_sage.py` | Exact exterior epimorphism and peripheral-image calculations. |
| `check_reference_results.py` | Consistency checks on saved result records. |
| `run_all.py` | Full native verification runner. |
| `reference_results/` | Complete results, triangulations, logs, environment and source hashes from the v1.0.1 native run. |
| `SHA256SUMS.txt` | SHA-256 checksums of the distributed files, excluding the manifest itself. |

## Verification scope and provenance

The core proof scripts, input triangulations and expected intervals are
unchanged from v1.0.0. The complete successful native run of the revised
pipeline is distributed without modification in `reference_results/`.
Its `run_status.json` records completion of all five steps and SHA-256
hashes of the proof scripts and inputs; those hashes agree with the
files distributed here. The recorded run completed on 10 December 2026
at 23:02:11 UTC (11 December 2026, 08:02:11 JST).
The earlier reference records are not duplicated in this release.
The saved-record consistency checker does not rerun Sage or GAP; the
native runner does.

Only the first diagram is transcribed. The identification of the first and
last underlying links, with the dotted and attaching roles exchanged, is
used from Livingston's original construction (Section 1, pp. 524–525).
The second diagram and its independent computational link identification
are not needed for the proof. The original figure images are not distributed;
readers must visually compare the first transcription with Livingston's
figure (or the labeled diagram in the paper). The script checks the
combinatorial consistency of that transcription, not the image itself.
See [diagram/README.md](diagram/README.md).

The proof scripts were developed with the assistance of generative AI
and executed and checked by the author. Citation information is in
`CITATION.cff`; the software license is in `LICENSE`.
