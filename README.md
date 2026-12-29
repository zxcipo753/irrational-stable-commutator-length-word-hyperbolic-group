# Irrational Stable Commutator Length in a Torsion-Free Word-Hyperbolic Group

Qian Peng and Peiwei Wu · December 29, 2026

[Manuscript](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py) · [Citation](CITATION.cff)

The paper constructs a torsion-free word-hyperbolic group $G$ with an element $g=z^{119}\in[G,G]$ satisfying

$$
\operatorname{scl}_G(g)=\frac{14440-\sqrt{1640}}{240}.
$$

This disproves Calegari's conjecture in [Kourovka Notebook Problem 18.40, p. 131](https://kourovkanotebookorg.wordpress.com/wp-content/uploads/2026/12/21tkt-2.pdf#page=131). Piecewise rational linearity fails on the rational line spanned by $g$. Rationality for closed surface groups remains open.

## Reproduction

From this directory, check the distributed files before rebuilding the PDF.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
python3 verify.py
~~~

The verifier uses only the Python standard library (Python 3.8 or later). It compares the substitution words with the manuscript, checks the overlaps for the presentation of $H$, and verifies the window, exponent-sum, quadratic-field and covering calculations. The numerical checks of the filling formulas cover depths 1 through 64. The proofs for all words, surfaces and depths are in the paper.

To rebuild the PDF, run `tectonic main.tex`. The bibliography is included in the source.

[Repository](https://github.com/zxcipo753/irrational-stable-commutator-length-word-hyperbolic-group) · Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)
