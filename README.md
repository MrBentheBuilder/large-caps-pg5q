# Large caps in PG(5,q) from conics and quadratic characters

MrBentheBuilder, Independent Researcher  
26 December 2026

[Read the preprint](caps.pdf) · [Zenodo DOI](https://doi.org/10.5281/zenodo.25667243) · [2,450-point coordinates](supplement/cap_pg513_2450.txt) · [Verification program](supplement/check13.py)

This preprint has not undergone external peer review. The paper describes the role of AI in the research and writing. The manuscript and data use CC BY 4.0. The Python code uses the MIT License. See [license terms](LICENSE.md).

**Suggested citation**  
MrBentheBuilder (2026). *Large caps in PG(5,q) from conics and quadratic characters*. Version 1.0.0. Zenodo. https://doi.org/10.5281/zenodo.25667243
The editable LaTeX source caps.tex includes its bibliography. Compile with Tectonic or run XeLaTeX twice. No external figures or bibliography files are required. SHA256SUMS covers every other file in the distribution.

## What the data certify

Theorem 1 gives (q+1)(q²+5) points for every odd prime power q ≥ 7. The analytic proof covers q ≥ 263. The 61 vectors in supplement/certificates cover all smaller cases. Theorem 2 is analytic and gives an improvement of order at least q log q over the 1999 family. Theorems 1 and 2 give existence bounds. Neither asserts completeness. The separate 1,563-point cap in Appendix A is complete. Appendix B reproduces the q = 7 vector.

## Reproduce the checks

Run from the supplement directory with Python 3.10 or newer and normal assertions enabled. The reference run used Python 3.14.7 and NumPy 2.5.3. For the essential finite checks the Python standard library suffices.

    python certify.py
    python cubics.py
    python original.py
    python check_cap.py

* certify.py checks every field, every label and every projected triple by grouping lines. Expect 61 fields and 2,365,768 base triples. See certified.csv.
* cubics.py checks the two exceptional fields in Proposition 8. The minimum number of admissible parameters is one at each of 17 and 19.
* original.py reconstructs the orbit decomposition of the separate 1,563-point example. Its additional prime-field screen lists candidates surviving a necessary test. A survivor need not be a valid extension.
* check_cap.py checks the original coordinates, including the 1,220,703 secants and 177,156 covered points. The LF coordinate file has SHA-256 62bbdf8fe77cff3a380a0a7394fc263e996185593bab89aa6448ca9e3d95ca34.

The independent checks below need NumPy.

    python independent.py
    python obstruction.py
    python expand.py 11 --write lift11.txt --direct
    python direct.py 11 cap_pg511_1563.txt
    python check13.py
    python find13.py

* independent.py constructs the field by companion matrices, enumerates edges by step and ordinate, then tests all norm ratios. Expect the same total and 244 detected one-label corruptions. See norm-check.csv for field parameters and individual SHA-256 values.
* obstruction.py uses affine combinations directly. In blocks.csv the surviving count is zero for all 18 fields from 17 through 73. The additional fields below 17 are comparisons. Each candidate is a proposed full block outside the core.
* expand.py reads a stored certificate. The optional --direct flag uses direct.py to test collinearity by projecting away each point. At q = 11 this yields 1,512 points. This quadratic check is intended for small q. The original coordinates are a different cap. A coordinate file uses one projective representative per line, six integers separated by spaces, first nonzero coordinate one.

## The five-direction example

Appendix B also gives a separate complete 2,450-point cap at q = 13. The independent program check13.py reconstructs the coordinates in cap_pg513_2450.txt from five13.bin, checks equality, enumerates 3,000,025 secants and checks coverage of 402,234 points. NumPy is the only dependency. Run python direct.py 13 cap_pg513_2450.txt for a second test of collinearity. This example has 175 labels with all six infinity labels one. The file five13.bin is separate from the 61 four-direction certificates. The 2,436-point example at the same order uses a different assignment.

The optional find13.py search reproduces all 175 labels by backtracking with arc consistency. It compares the result with five13.bin and leaves the file unchanged.

## Construction

    python analytic.py 263 4
    python analytic.py 49 3
    python generate.py

The first two commands implement Proposition 7. They select a primitive element, order a spanning tree from leaves to root and use exact integer comparisons for the sufficient inequality. For q = 263 expect 137,812 base pairs and 18,261,936 points. The programs use quadratic-size field tables. Writing every point with --write can require substantial disk space.

Run generate.py only in a working copy. It recreates all certificate files by deterministic seeded search using lift.py. Search order and labels can depend on the Python version. Verification is independent of search history. The small-field search may use an arbitrary nonsquare and vertex order because its outputs are checked directly. At q = 7 the four direction codes are 1, 2, 5, 6. In other fields they are 0, 1, 2, 3. In characteristic three code 3 represents the indeterminate, distinct from zero. Section 5 defines the field representation, vector order and byte widths.

The programs operate locally. No web service is needed to verify the results.
