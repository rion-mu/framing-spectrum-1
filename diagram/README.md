# Figure 1: first-diagram transcription

This directory records the human transcription of the **first diagram**
of Figure 1 in C. Livingston, *Mazur manifolds and wrapping numbers of knots
in S^1 x S^2*, Houston J. Math. 11 (1985), 523–533, printed p. 525
([journal issue](https://www.math.uh.edu/~hjm/vol11-4.html)). The fixed PD,
signed Gauss words, crossing signs and component roles are recorded in
`figure_transcription.json`. The first and last diagrams represent the same
underlying link with the handle roles exchanged, as used in the paper
(see Livingston, Section 1); no independent last-diagram calculation is
needed.

## Reproduce

With Python and SnapPy 3.3.2, from the repository root:

```sh
python diagram/verify_diagram.py --output-dir diagram_recheck
```

Choose a fresh output directory and do not use `-O` or `PYTHONOPTIMIZE`.
The script reconstructs the PD from the Gauss words, compares it with the
literal PD in `exact_pd_bridge.py`, and checks crossing signs, component
ordering and directions, linking number +1, zero self-writhes and the
unknot checks. It saves `first_from_PD.tri` and `diagram_result.json`.
The component with edges 0 through 25 is the attaching component in the
first diagram; the component with edges 26 through 35 is dotted. Zero
filling on cusp 1 produces E_K, while zero filling on cusp 0 produces E_J.
The marked exterior identifications are verified separately by
`exact_pd_bridge.py`, which is invoked by `verify_geometry.py`.

The original crop is not distributed. If a local `first_diagram_crop.png`
is provided in this directory, its SHA-256 is checked. The optional
`--source-pdf original-scan.pdf` checks only the source PDF's SHA-256.
Neither checksum nor the combinatorial checks establish the correctness of
the human reading of the figure: that is a visual comparison with the
original diagram or the labeled diagram in the paper.
