Gibbs measures and spontaneous polarization in the symmetric eight-vertex model

Qian Peng and Peiwei Wu  
December 30, 2026  
Correspondence to Qian Peng at qianpeng@student.unimelb.edu.au

https://github.com/zxcipo753/symmetric-eight-vertex-exact-polarization-gibbs-classification

The paper classifies all zero-field arrow Gibbs laws of the symmetric eight-vertex model on the square lattice with strictly positive weights. There is a unique law if the largest weight is at most the sum of the other three. Under strict inequality the effect of arbitrary admissible exteriors decays exponentially in total variation on every concentric square of fixed relative radius less than one. At equality the statement concerns fixed finite windows and gives no rate.

In each ordered region there are two extremal laws. Their mean relative arrows are the two signs of the Baxter–Kelland product after choosing the dominant type as reference. Reference stubs select the positive law with exponentially small error on a square of some positive relative radius depending on the weights. On even square tori a positive field removed after the thermodynamic limit selects the same law. For real fields tending to zero the paper also gives the limiting mixture whenever the field times the number of vertices has a limit in the extended real line.

## Reading the paper

The introductory theorem specifies the arrow, field and elliptic conventions. Sections I and II treat spectral separation and the one-point product. Section III passes from rows to Gibbs laws, accounts for simultaneous face reversal and treats field selection. At fixed positive field in the reference direction the boundary estimate there implies uniqueness among periodic laws in the ordered region and on its critical boundary. Section IV proves buffered mixing and quantitative selection by reference stubs. Section V treats critical uniqueness at zero field.

## Reproduction

Check the distributed files before regenerating the PDF.

    shasum -a 256 -c SHA256SUMS.txt

Run the finite checks with Python 3.8 or later. The script uses only the standard library. It needs no input files or network connection. Failed checks raise exceptions even with optimization enabled.

    python3 -W error -I -B -O verify.py

Integer and rational tests cover the local gauges and duality, finite pinned contractions, four torus twists, bond weights, Euler counts and projected traces. Floating-point tests cover the elliptic and transfer identities, the normal variation at criticality, the one-point product and the numerical examples. The program tests 68 height columns and computes 288 projected trace records. It checks finite eigenvector residuals. It cannot establish the spectral gap, the limits of cut vectors, spatial mixing or the infinite-volume Gibbs classification.

To write the optional table beside the script, run the command below in a working copy. A default run compares the recomputed rows with the table if one is present.

    python3 -W error -I -B -O verify.py --csv

Each row of the table specifies the weight c in (1, 2, c, 1), width, relative flux, carrier flip, closure sign, reversal and shift. The denominator traces four rows with the indicated projection and shift. The horizontal and vertical numerators mark corresponding edges in two consecutive rows with that same denominator. The closure sign uses the final carrier. The horizontal mark uses the incoming carrier. Signed ratios need not be probabilities. The shift is a trace insertion. Commutation is tested with the seam-adjusted regular shift.

Rebuild the paper with Tectonic. The bibliography is part of the source.

    tectonic main.tex

The release distribution includes the LaTeX manuscript (`main.tex`), compiled PDF (`main.pdf`), verifier (`verify.py`), README, citation and deposit metadata, the Stage-1 Lean 4 companion, and a checksum manifest. Version `v1.1.1` (preserving the original first-release date December 30, 2026) refines the exposition and Section V attribution while leaving every formal statement and proof unchanged, with the Lean 4 companion line index refreshed accordingly. The license is Creative Commons Attribution 4.0 International.

## Lean 4 verification

The Stage-1 companion `EightVertex-lean4-stage1.tar.gz` contains 134 named theorems in 18 modules. These include local Yang–Baxter relations under explicit addition identities, commutation for the four seams with a nonsingular intertwiner, plane and torus spin lifts, finite resampling and marked-edge duality, pinned positivity under the stated connectivity and weight assumptions, and local critical bond and height inequalities. The scalar product converges to a value strictly between zero and one for `0 < q < x² < 1`.

All nine numbered results and the introductory theorem still require arguments in the paper. The library does not prove the spectral gap, Schmidt limits, infinite-volume existence, periodicity and classification, spatial mixing, the field limits and zero locations, quantitative boundary selection, or the formula for the Gibbs expectation.

Unpack the companion in a new subdirectory beside `main.tex`. From that subdirectory run

    python3 -I -B check_bundle.py
    python3 -I -B check_scope.py ../main.tex

The first command verifies file integrity, the export and the two recorded runs. The second checks the manuscript and statement fingerprints against this exact source. The Lean inputs and kernel records agree with the archived companion. The manuscript index and integrity data refer to the accompanying text. Neither command replays proofs. See `SCOPE.md` in the archive for the mathematical comparison.

## Author contributions and use of AI

Qian Peng and Peiwei Wu conceived the research program, shaped the mathematical framework and proof strategy, reviewed and revised the manuscript and the Lean 4 formalization scope, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, Lean 4 formalization, verification scripting, and manuscript drafting.
