# Prescribing Algebraic Stable Commutator Length in Torsion-Free Word-Hyperbolic Groups

Qian Peng and Peiwei Wu · December 29, 2026 · v1.1.0

[Manuscript](main.pdf) · [LaTeX source](main.tex) · [Exact finite checks](verify.py) · [Citation](CITATION.cff) · [Checksums](SHA256SUMS.txt)

Every nonnegative real algebraic number occurs as stable commutator length in the commutator subgroup of a torsion-free word-hyperbolic group. For a positive target $s$, Theorem 1 gives a generator $z$ of infinite order with

$$
\operatorname{scl}_G(z)=s,\qquad
\operatorname{cl}_G(z)=\lceil s+1/2\rceil .
$$

This is the least possible commutator length. With $d=\max\{2,[\mathbb Q(s):\mathbb Q]\}$, the presentation uses $3d+4$ generators and $2d+1$ relators. Zero is realized by the identity with commutator length zero. Any finite list can be realized simultaneously.

For each algebraic $\xi>5/2$, Theorem 2 realizes the values $\xi-1/n$ for all $n\ge3$ and the limit $\xi$ in one fixed group. The group may depend on $\xi$.

## Guide to the construction

- Sections 2–4 bound the cost of signed surfaces and convert two integer weights per letter into the prescribed stable and ordinary lengths.
- Section 5 chooses one substitution for an embedded real number field. Increasing the powers used for the weights leaves the substitution fixed.
- Section 6 gives the accumulation words. Section 7 gives two thirteen-generator examples with values $1/(65538-\sqrt[3]{4})$ and $\sqrt[3]{2}/4$.
- Section 8 gives the eight-generator group with $\operatorname{scl}_G(z^{119})=(14440-\sqrt{1640})/240$. It answers [Kourovka Problem 18.40](https://kourovkanotebookorg.wordpress.com/wp-content/uploads/2026/12/21tkt-2.pdf#page=131) in the negative and prescribes the values of a defect-one extremal quasimorphism on both attaching loops.
- Section 9 discusses the right-computable upper bound. The full spectrum remains open.

## Reproduction

Check the distributed files before rebuilding the PDF. The verifier uses only the Python 3.8+ standard library.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
python3 -B verify.py
tectonic main.tex
~~~

The bibliography is included in the source. The verifier also runs by itself. With the source alongside it, it compares five printed substitution words, five parameter rows and both large cubic weight rows against the computed or stored data.

| Example | Finite checks |
| --- | --- |
| Algebraic prescriptions | Degrees 2–6, exact field operations, isolating intervals, projections, contraction, overlaps, weights and odd covers |
| Cubic field | Five targets at depths 0–64 and 3,993 signed cost comparisons for the small example |
| Rational field | Candidate rejection and acceptance, a concrete substitution and the half-integer endpoints $1/2,3/2,5/2$ |
| Accumulation | Word balance, reduction, hypotheses and arithmetic of Calegari's formulas for $3\le n\le128$ |
| Eight-generator group | All 55,611 pairs of signed cyclic starts in the ascending extension, integral homology, quadratic identities, dual coefficients and covering calculations at depths 1–64 |

The paper proves the general existence, surface, group-theoretic, limiting and duality arguments. The script checks finite data and substitutions into cited formulas. It does not minimize genus over arbitrary surfaces or compute free-group stable commutator length independently.

## Title history

The former title (v1.0.0) was *Irrational Stable Commutator Length in a Torsion-Free Word-Hyperbolic Group*. The algebraic prescription and the worked quadratic construction appear together in this manuscript.

[Repository](https://github.com/zxcipo753/irrational-stable-commutator-length-word-hyperbolic-group) · Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)
