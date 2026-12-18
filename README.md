# Girth and Algebraic Connectivity in Regular Networks

[Yi Lu](https://orcid.org/0009-0009-0538-2902) · Version 1 · 18 December 2026

For odd positive t and integers 0 ≤ 12s ≤ t, put n = 15t and d = 6(t − s). A connected regular graph of girth three attains algebraic connectivity 5d/6, while every triangle-free competitor has algebraic connectivity at most 118d/143. Girth four is feasible. Thus every maximizer contains a triangle. A separate example gives a strict reversal at n = 21, d = 8. These comparisons disprove [Exoo, Kolokolnikov, Janssen and Salamon, Conjectures 7 and 8](https://doi.org/10.1002/jgt.23146) in their unrestricted form.

The note concerns simple undirected graphs, unweighted Laplacians and continuous-time consensus. It does not settle the cubic or quartic versions or find all optimizing graphs. Qualitative counterexamples at 15 and 21 vertices already follow by combining [Cioabă et al., Theorem 3.2(5),(7)](https://doi.org/10.1137/15M1030935), [Koledin and Stanić, Theorem 2 and Table 1](https://doi.org/10.2298/AADM130710013K) and [Cambie et al., proof of Theorem 8](https://doi.org/10.1002/jgt.22857). The main result here gives a uniform quantitative comparison for an infinite family. The 21-vertex circulant is a convenient witness. Known graphs attain at least 7 at that order and degree.

## Reproduce

Read [the paper](paper.pdf) or build [the source](paper/main.tex) twice with pdfLaTeX, TeX Live 2026. From a disposable copy of this directory run

~~~sh
python3 -I verification/verify.py
cd paper
pdflatex -no-shell-escape -halt-on-error main.tex
pdflatex -no-shell-escape -halt-on-error main.tex
~~~

The checker uses only the Python standard library, with exact integers and rational numbers. Tested with CPython 3.9.6. Success ends with "All exact certificates passed." An arithmetic mismatch raises an exception even when assertions are disabled.

## How the certificates cover the claims

| Claim | Certificate | Coverage |
| --- | --- | --- |
| Lemma 2 | local_bound | Both rational endpoints. Every independent subset of the pentagon, every disjoint ordered pair for an edge and every ordered pair for independent draws. The residual is certified on the entire interval by a polynomial identity. |
| Theorem 1 | local_bound and family | First endpoint, both 15-vertex bases, their required graph properties, the Kneser identity, shift permutations and linear inequalities on the rays (1,0), (12,1). Every admissible (t,s) is (t−12s)(1,0) + s(12,1). |
| Proposition 3 | local_bound and order21 | Second endpoint, both 21-vertex adjacency matrices and an exact annihilating polynomial on the perpendicular complement of the constants. |

The proof of completeness is in the paper. The computation certifies finite inequalities and identities after reduction. It relies on the cited odd-cycle theorem, counting and averaging, the variational principle, and the spectral and connectivity arguments for products. These mathematical deductions are checked in prose. There is no Lean formalization. No sampling or floating-point eigensolver is used as evidence.

## Provenance

Yi Lu specified the research direction. OpenAI Codex (GPT-6) performed the derivation, literature search, drafting and checker implementation. The text was primarily AI-generated. At submission no human has checked and understood the mathematical work. No claim of priority, journal acceptance or platform endorsement is made.

## Licensing

The paper, its LaTeX source and this README are licensed by Yi Lu under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The verification code is distributed under the [MIT License](verification/LICENSE).
