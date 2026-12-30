# Prescribing Algebraic Stable Commutator Length in Torsion-Free Word-Hyperbolic Groups

Qian Peng and Peiwei Wu · December 29, 2026

[Zenodo concept DOI for all versions](https://doi.org/10.5281/zenodo.25751962)

[LaTeX source](main.tex) · [Exact finite checks](verify.py) · [Citation](CITATION.cff) · [Checksums](SHA256SUMS.txt)

Every nonnegative real algebraic number occurs as stable commutator length in the commutator subgroup of a two-generator torsion-free word-hyperbolic group. For a positive target $s$, Theorem 1 gives a generator $z$ of infinite order in that subgroup with

$$
\operatorname{scl}_G(z)=s,\qquad
\operatorname{cl}_G(z)=\lceil s+1/2\rceil .
$$

Both the generator count and the ordinary length are minimal. For $e=[\mathbb Q(s):\mathbb Q]$ we give $e+1$ relators with a named generator or $e$ relators with a word. These bounds are attained as minimum presentation counts for the respective groups constructed here. Other groups realizing $s$ may need fewer relations. The intermediate presentation uses $3d+4$ generators and $2d+1$ relators for $d=\max\{2,e\}$. Finite lists occur simultaneously with optimal ordinary lengths. The identity realizes zero.

For each real algebraic $s\ge 0$, one two-generator group in this class realizes $s$ plus every finite sum of terms $1-1/(2n)-1/(2m)$ with integers $n,m\ge2$. At $s=0$ one can take the free group of rank two. In particular each real algebraic $\xi\ge3/4$ can occur on a generator of optimal ordinary length with the values $\xi-1/(2m)$ in the same group for all $m\ge2$. The group may depend on $\xi$. This gives a sufficient threshold for accumulation, with no claim of a first accumulation point.

## Guide to the construction

- Sections 2–4 bound the cost of signed surfaces and convert two integer weights per letter into the prescribed stable and ordinary lengths.
- Section 5 chooses one substitution for an embedded real number field. Increasing the powers used for the weights leaves the substitution fixed.
- Section 6 computes a two-parameter family by gluing surfaces along four kinds of turns. It also gives explicit words for the sequence with limit $s+5/2$. Section 7 gives two thirteen-generator examples with values $1/(65538-\sqrt[3]{4})$ and $\sqrt[3]{2}/4$.
- Section 8 gives the eight-generator group with $\operatorname{scl}_G(z^{119})=(14440-\sqrt{1640})/240$. It answers [Kourovka Problem 18.40](https://kourovkanotebookorg.wordpress.com/wp-content/uploads/2026/12/21tkt-2.pdf#page=131) in the negative and determines the values of every normalized extremal quasimorphism on both attaching loops.
- Section 9 proves an embedding preserving ordinary commutator length on the derived subgroup and stable length on real boundary chains, and completes the two theorems.
- Section 10 gives the right-computable upper bound and describes the scope of both verification methods.

## Reproduction

Check the distributed files before rebuilding the PDF. The verifier uses only the Python 3.8+ standard library.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
python3 -B -W error verify.py
SOURCE_DATE_EPOCH=0 tectonic -X compile main.tex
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

## Earlier archived formalization

This analytic revision does not bundle a Lean 4 archive. The [earlier deposit](https://doi.org/10.5281/zenodo.25762951) includes a Stage-1 archive proving Lemma 2.1 in full and partial statements for the prior parameter choices; the sharpened constants, two-parameter family, dual argument, two-generator embedding in Proposition 9.1, and presentation bounds here are proved analytically in the paper.

## Title history

The former title was *Irrational Stable Commutator Length in a Torsion-Free Word-Hyperbolic Group*. The algebraic prescription and the worked quadratic construction appear together in this manuscript.

[Repository](https://github.com/zxcipo753/irrational-stable-commutator-length-word-hyperbolic-group) · Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)
