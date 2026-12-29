Gibbs measures and spontaneous polarization in the symmetric eight-vertex model

Qian Peng and Peiwei Wu  
December 30, 2026  
Correspondence to Qian Peng at qianpeng@student.unimelb.edu.au

https://github.com/zxcipo753/symmetric-eight-vertex-exact-polarization-gibbs-classification

The paper classifies infinite-volume Gibbs measures on arrows for strictly positive symmetric eight-vertex weights on the square lattice. The largest weight determines the three cases. If it is smaller than the sum of the others, the joint law on a concentric square of one quarter the radius becomes exponentially insensitive to the exterior. At equality the law is unique. If it is larger, there are two extremal laws. After choosing the dominant type as reference, their mean relative arrows are the two signs of the Baxter–Kelland product. Reference stubs select the positive law, as does a positive field sent to zero after the even-torus limit.

Reading the paper

The theorem gives the arrow, field and elliptic conventions. Sections I and II treat spectral separation and the one-point product. Section III handles arbitrary boundary data, the quotient by simultaneous face reversal and the field limit. Section IV proves the buffered estimate and identifies the pinned state by duality. Section V treats the critical surface. Strict positivity is used throughout. The theorem gives no critical rate of convergence.

Reproduction

Check the distributed files before regenerating the PDF.

    shasum -a 256 -c SHA256SUMS.txt

Run the finite checks with Python 3.8 or later. The script uses only the standard library. It needs no input files or network connection. Failed checks raise exceptions even with optimization enabled.

    python3 -W error -I -B -O verify.py

Integer and rational tests cover the local gauges and duality, finite pinned contractions, four torus twists, bond weights, Euler counts and projected traces. Floating-point tests cover the elliptic and transfer identities, the normal variation at criticality, the one-point product and the numerical examples. The program tests 68 height columns and computes 288 projected trace records. It checks finite eigenvector residuals. It cannot establish the spectral gap, the limits of cut vectors, spatial mixing or the infinite-volume Gibbs classification.

To write the optional table beside the script, run the command below in a working copy. A default run compares the recomputed rows with the table if one is present.

    python3 -W error -I -B -O verify.py --csv

Each row of the table specifies the weight c in (1, 2, c, 1), width, relative flux, carrier flip, closure sign, reversal and shift. The denominator traces four rows with the indicated projection and shift. The horizontal and vertical numerators mark corresponding edges in two consecutive rows with that same denominator. The closure sign uses the initial carrier. Using the final carrier instead gives the same four-row expressions because any seam sign occurs an even number of times. Signed ratios need not be probabilities. The shift is a trace insertion. Commutation is tested with the seam-adjusted regular shift.

Rebuild the paper with Tectonic. The bibliography is part of the source.

    tectonic main.tex

The manifest covers the distributed source, PDF, verifier, README and citation file. Rebuilding the PDF can change its checksum. The license is Creative Commons Attribution 4.0 International.
