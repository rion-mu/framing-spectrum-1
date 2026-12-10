# Figure 1: transcription and exact link identification

This directory records a human transcription of the **first and last diagrams of Livingston's Figure 1**, printed page 525 (page 3 of the supplied PDF). It connects those drawings to the fixed PD code used by the computational supplement.

## Inspect the visual input

Consult the first and last diagrams of Figure 1 in Charles Livingston, *Mazur manifolds and wrapping numbers of knots in S^1 x S^2*, Houston J. Math. 11 (1985), 523–533, printed p. 525 ([journal issue](https://www.math.uh.edu/~hjm/vol11-4.html)). The signed Gauss words, crossing signs, coordinates, PD codes, component roles, and source checksums are in `figure_transcription.json`.

The original crops and annotated PDF are not redistributed in this edition because reuse rights have not been established. If locally supplied under the recorded filenames, the checker validates their SHA-256 hashes. Otherwise it explicitly reports `NOT_SUPPLIED` and continues with the exact combinatorial checks. The original source-PDF hash can still be checked with `--source-pdf`.

The diagram reading is human input. The checker does not perform image recognition, recognize crossings from pixels, or prove that a human transcription matches an image. Readers should compare the transcription against the original Figure 1. The subsequent Gauss-word, PD, and triangulation checks are exact computations.

## Run the checks

Use ordinary Python with **SnapPy 3.3.2** installed; Sage and ReportLab are not needed. From the repository root:

```bash
python diagram/verify_diagram.py --output-dir diagram_recheck
```

The output directory must not already exist. Do not use `python -O` or enable `PYTHONOPTIMIZE`; the script rejects optimized execution. An optional original-scan argument checks byte identity with the recorded source:

```bash
python diagram/verify_diagram.py --output-dir diagram_recheck_with_source \
  --source-pdf original-scan.pdf
```

This optional argument checks only the source PDF's SHA-256, not its visual content. The expected last line is:

```text
ALL DIAGRAM CHECKS PASSED
```

`reference/` contains a fresh successful run, its log, and the resulting triangulations. Later runs may find a different sequence of topological moves. Acceptance always requires the same exact peripheral correspondence. Reaching the finite search limit is a failed search, not evidence that the links differ.

## What the checker proves from the transcription

For each diagram, every crossing must have exactly one over-visit and one under-visit, with consistent signs. The script constructs the PD from these words and compares it with the recorded PD. For the first diagram, it additionally compares the result with the literal `PD` in the main `exact_pd_bridge.py`, without executing that script. It checks the component ordering and directions, linking number $+1$, and zero self-writhe of both components. Each long component reduces to a single unknot using Reidemeister I/II moves; each ellipse has no self-crossings.

The script then builds the two link exteriors and searches using `randomize()`, which performs topological triangulation moves. It accepts only an exact combinatorial `isomorphisms_to()` result with the following data:

| First diagram component | Last diagram component | Peripheral matrix |
| --- | --- | --- |
| 0: long attaching component $K$ | 1: dotted ellipse | Identity |
| 1: dotted ellipse | 0: long attaching component $J$ | Identity |

SnapPy's link constructor uses the right-hand meridian and the preferred longitude with zero linking with its own component. This convention is explicit in the version 3.3.2 kernel's `link_complement.c`, functions `add_meridians` and `adjust_longitudes`.

The two matrices preserve these meridians and preferred longitudes individually. Their determinants are $+1$, so the map preserves the boundary and ambient orientations. Because it preserves meridians, the exterior map extends over meridional fillings to an orientation-preserving map of the links in $S^3$. Preserving the preferred longitudes also preserves every integer framing: $n\mu+\lambda$ maps to $n\mu+\lambda$, with no sign or framing shift.

Therefore the last diagram is identified with the same fixed two-component link with the dotted and attaching roles exchanged. Replacing the dotted circle by zero surgery gives coefficients $(n,0)$ for the first diagram and $(0,m)$ for the last, in the fixed first-diagram ordering. This identifies the diagrams and their reference framings; it does not replace Livingston's separate Kirby-move argument for the diffeomorphism of the zero-framed four-manifolds.

All acceptance checks use combinatorial maps and integer peripheral data. No numerical volume comparison, numerical isometry test, or claim of geometric canonicality is used. Raw exterior triangulations and the accepted bridge triangulations are saved, then the accepted map is checked again after reloading the saved files.
