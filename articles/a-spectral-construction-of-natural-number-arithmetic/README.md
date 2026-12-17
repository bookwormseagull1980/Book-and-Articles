# Arithmetic from Minimal Change I: The Spectral Formation of Natural Numbers

[**Read or download the paper**](A%20Spectral%20Construction%20of%20Natural-Number%20Arithmetic.pdf) · [Part II: Prime Decomposition and Stability under Composition](../prime-decomposition-and-operator-responses-in-spectral-natural-number-arithmetic/README.md)

Author: [Jinku Guo](https://orcid.org/0009-0000-6600-6171)

Work type: Research article · Mathematics · 150 pages

SSRN: [Abstract and download page](https://ssrn.com/abstract=7421398) · [10.2139/ssrn.7421398](https://doi.org/10.2139/ssrn.7421398)

Zenodo: [10.5281/zenodo.22512592](https://doi.org/10.5281/zenodo.22512592)

Current repository copy: [main](https://github.com/bookwormseagull1980/Book-and-Articles/tree/main/articles/a-spectral-construction-of-natural-number-arithmetic)

Updated: 17 December 2026.

## Abstract

We construct the natural numbers as modes of a correlation operator and study what arithmetic evaluation forgets about their formation. For faithful irreducible orthogonal actions of nontrivial compact connected Lie groups, we compare the responses of different inputs to a common random increment. Among nontrivial weakly continuous symmetric convolution semigroups on the corresponding Lie algebras, the least real rank of the joint infinitesimal correlation is two. Equality selects a rotation plane and a Gaussian law up to scale. The local and integral scales of the correlation determine an interval whose oriented Neumann modes admit two operations, pointwise multiplication and composition. Winding degree identifies the resulting ordered semiring with the nonnegative integers. A number may have many expressions. With unit constructor coefficients and product inputs, consistency between the formation of an expression and its subsequent use determines a unique conditional law. The possible last steps are equiprobable, although the completed trees need not be. We use the Gaussian masses and the conditional weights to define a nonnegative trace-class operator on expression amplitudes. For any strictly positive conditional law, there exist preparations with identical initial value coefficients and distinct value coefficients at a prescribed positive time. The compressed evolution determines the memory kernel. Its integral gives the supremum of the reductions in quadratic cost attainable at a prescribed value observation.

## Research overview

### When is a number enough?

To add one to six, we need never ask how the six was obtained. We may have added six units or multiplied a sum of three units by a sum of two. Either expression can replace the other in every subsequent sum and product. Suppose instead that each operation contributes a random displacement. The first calculation takes five operations, the second four. Does a measurement of the value still tell us enough to predict a later measurement of the same kind?

Figure 1 (p. 2) follows these two expressions from their unit leaves to a common value and then to two different tests. Arithmetic substitution identifies the trees. An evolution acting on the relations between parents and children can distinguish preparations which initially agree in every value coefficient. Equation (12.18), p. 87, locates the first difference in the observed unit coefficient: it comes from using six to form seven.

### Two comparisons of change

If a change can be undone, comparing two changes amounts to composing one with the inverse of the other. On an additive line the corresponding comparison of independent increments is their difference. For symmetric laws it has the same distribution as their sum. Thus the autocorrelation belongs to the same convolution family and can itself enter a further comparison. This equality of laws does not make the independent draws statistically dependent.

A second experiment applies **one and the same increment** to several inputs. Now the question is how many independent first-order responses the increment can produce. This is measured by the real rank of the infinitesimal Gram kernel of these joint responses. A small change in magnitude need not reduce this rank.

Theorem 3.7 (p. 11) minimizes the rank jointly over faithful irreducible orthogonal actions of nontrivial compact connected Lie groups and nontrivial weakly continuous symmetric convolution semigroups on their Lie algebras. The rank is at least the dimension of the real representation. At equality with the minimum two, the action is planar. Varying the sensitivity of the comparison then distinguishes a Gaussian fluctuation from the finite chords produced by jumps. The rank condition excludes the jump part. The square-root scaling of the Gaussian law follows from the selection.

### Arithmetic on the correlation modes

The local and integral scales measure different properties of the correlation profile: its behaviour near agreement and its total extent. They specify the ends of an interval. Within the separated, nondegenerate homogeneous local boundary class, preservation of constants selects the Neumann operator. The response orders the modes. A choice of orientation gives circle maps on which the operations can be performed directly:

- **Modulation:** multiplying the maps pointwise adds their winding degrees. Modulation by the first positive mode gives the successor.
- **Cascade:** composing the maps multiplies their degrees. Irreducibility for composition, with the unit excluded, identifies the prime modes.

Theorem 6.4 (p. 46) identifies the resulting ordered semiring with the nonnegative integers. The construction uses ordinary analysis, including integer indices and induction. The distinction is that the order and operations on the modes are specified by their responses and actions before winding degree identifies the resulting arithmetic.

Orthogonality and correlation answer different questions. Degrees two and three give orthogonal functions on the circle. Under a common increment their normalized correlation rate is six, the degree of the cascade. Twice that rate is the excess energy of the pointwise product: 5² − 2² − 3² = 12. The two operations and their energy relations are transported together under changes of scale and orientation.

### A probability law on expressions

Each reduced expression retains input order, brackets and operation type. The set of expressions evaluating to a given value is finite. Specifying the Gaussian mass of that value does not determine how it is distributed among the trees. Theorem 8.1 (p. 58) imposes a consistency condition: an expression must carry the same amplitude when it is used as a child as it did when it was formed. With unit constructor coefficients and product inputs this determines the conditional law.

At four there are four possibilities for the last operation: 1 + 3, 3 + 1, 2 + 2 and 2 × 2. Each has probability 1/4. The first two admit two choices each for the expression of three. Consequently four of the six trees have probability 1/8 each, the other two probability 1/4 each. Sampling uniformly from the six completed trees would instead give probability 1/6 to multiplication. One can tell the two laws apart by recording only the last operation.

Six is the first value with two possible formation lengths. Under the coherent law, five operations occur with probability 5/7 and four with probability 2/7. These are probabilities of lengths, not of individual trees. Given independent Gaussian increments of variance t, the displacement conditioned on six is a mixture of centred Gaussians of variances 5t and 4t. Its fourth cumulant is 30t²/49. Two trials sharing a tree but drawing fresh increments have uncorrelated displacements, yet their squares have covariance 10t²/49. Conditioning on length removes that dependence (Propositions 8.4–8.5, pp. 63–65).

### Observation, dissipation and memory

For a probability law, observing a value adds the masses of its expressions. For an amplitude vector, the observation pairs its coefficients with the square roots of the conditional probabilities. A difference of equal-valued trees need not cancel under the latter observation. The positive preparations in the opening experiment are chosen to agree under precisely this weighted test.

The assembly form weights the squared difference between a parent coefficient and the sum of its two child coefficients. Addition and multiplication specify the parent; the same incidence rule applies to both. With the reverse split rate normalized to one, the Gaussian mass bounds the contribution of a whole value independently of the size of its expression fibre. This gives a nonnegative self-adjoint trace-class operator on the infinite space of expression amplitudes (Proposition 11.2, p. 79). Traces at even degrees recover the probabilities that two independent draws of an expression coincide (Corollary 11.5, p. 82).

**Nonautonomy of evaluation.** Theorem 12.13 (p. 97) holds for every strictly positive conditional law, not just the coherent one. At any prescribed positive assembly time, no map of the initial value coefficients alone reproduces all subsequent readings at that time. The witnessing pair may depend on the time. A visible signal can grow from zero while the total squared norm decreases. Conversely, for the coherent law an infinite-dimensional family of differences dissipates without ever becoming visible to the value observation.

**What an intermediate measurement changes.** Compare an uninterrupted evolution with a second run in which the state is replaced halfway through by the lift of its measured value. The difference of the two responses, paired with the original value input, is the squared norm of the component discarded at the midpoint. Eliminating the unresolved coordinates leaves a memory integral and a separate term carrying the unresolved initial condition. The whole family of compressed evolutions determines the kernel. Its integral measures how much the quadratic cost can be lowered at fixed value; a first-moment condition decides whether the supremum of the savings is attained (Theorem 12.15 and Corollary 12.16, pp. 99–101).

## Reading guide

Page numbers below follow the printed text. Printed page 1 is page 5 in the PDF viewer.

| Question | Where to read |
| --- | --- |
| Why distinguish independent draws from a shared change? | Sections 1–3, pp. 1–19; Appendix A, p. 121 |
| How do two scales determine the window, and how do modes acquire arithmetic operations? | Sections 4–6, pp. 19–51; Appendix B, p. 126 |
| How can equal values have different expression probabilities and different conditional responses? | Sections 7–10, pp. 51–76; Appendix D, p. 132 |
| What does the assembly operator retain, and when do value observations suffice? | Sections 11–12, pp. 76–105; Appendix E, p. 139 |
| How do scalar completion and Hilbert space completion differ? | Section 13, p. 105; Appendix C, p. 129 |
| How does this account of arithmetic identity compare with other constructions of the natural numbers? | Section 14, p. 118; Appendix F, p. 142 |

For the observability question alone, compare the minimal observable representation (Proposition 12.5, p. 89), the three classes of tests (Proposition 12.7, p. 91) and the dimension calculation at four (Proposition 12.10, p. 94). At equal gains the subsequent value observations have rank two on the six expressions of four. Unequal gains in the specified family raise this rank to three. Allowing labelled adjoints of the constructors instead resolves every coefficient without changing the source.

## Research subjects and results

### Paper keywords

Natural numbers; Convolution semigroups; Neumann spectrum; Arithmetic expression trees; Trace-class operators; Memory kernels

### Research subjects and methods

- **Foundations of arithmetic:** natural-number objects; Peano arithmetic; ordered semirings; structural recursion; successor; arithmetic identity; substitution of equals; congruences; evaluation quotients; Euclidean division; unique prime factorization.
- **Probability and Lie theory:** reversible changes; compact connected Lie groups; faithful irreducible orthogonal representations; Gaussian increments; symmetric convolution semigroups; Lévy–Khintchine representation; autocorrelation; minimal rank; joint infinitesimal correlation.
- **Spectral and harmonic analysis:** correlation operators; local and integral scales; Neumann boundary conditions; heat semigroups; circle endomorphisms; winding degree; modulation; composition; scale transport; orientation; spectral approximation.
- **Expression laws:** arithmetic formula trees; ordered binary trees; expression enumeration; conditional formation probabilities; phase fibres; coherent amplitudes; conditional expectation; entropy; covariance; Gaussian mixtures; formation length; fourth cumulants.
- **Operator theory:** detailed balance; parent–child incidence forms; trace-class estimates; Gaussian tail bounds; Hilbert space compression; adjoints; observability; contraction semigroups; dissipation; memory kernels; Schur complements; quadratic minimization.
- **Arithmetic extensions and verification:** signed balances; rational ratios; nested intervals; certified real refinements; residue characters; finite precision; Hilbert norm convergence; formalized mathematics; Lean theorem proving.

### Chinese subject terms

最小变化；自然数的谱构造；算术身份；可逆变化；内生相关；共同增量；高斯卷积半群；相关尺度；诺伊曼谱；圆周映射；绕数；调制与级联；有序半环；后继与递归；素数不可约性；唯一分解；算术表达式树；生成历史；相位纤维；相干形成；条件概率；条件熵；共同变化响应；详细平衡；迹类算子；观测与耗散；记忆核；舒尔补；算术扩张；谱逼近；Lean 形式化。

## Public file

- [Read or download the PDF](A%20Spectral%20Construction%20of%20Natural-Number%20Arithmetic.pdf)
- [Citation metadata](metadata/CITATION.cff)
- [Persistent identifiers and repository information](metadata/IDENTIFIERS.yml)
- [SHA-256 checksum](metadata/SHA256SUMS)
- [Rights](metadata/RIGHTS.md)

The [companion Lean library](https://doi.org/10.5281/zenodo.23254521) contains formal results on the Gaussian source, spectral arithmetic, ordered expressions, conditional laws, detailed balance and assembly dynamics. Its theorem index and axiom audit record the scope of the formal proofs. This directory supplies the reading copy of the article; LaTeX sources and editable research files remain outside the repository.

## Citation and archival records

Jinku Guo. *Arithmetic from Minimal Change I: The Spectral Formation of Natural Numbers*. 2026. [Zenodo DOI: 10.5281/zenodo.22512592](https://doi.org/10.5281/zenodo.22512592). [SSRN DOI: 10.2139/ssrn.7421398](https://doi.org/10.2139/ssrn.7421398).

## Research context

[Part II](../prime-decomposition-and-operator-responses-in-spectral-natural-number-arithmetic/README.md) takes up the two orders of 2 + 3 and asks which distinctions survive composition and remain detectable. [Dynamics of Generated Spectra from Minimal Change](../dynamics-of-generated-spectra-from-minimal-change/README.md) studies weighted spectral evolution and finite observations. The philosophical sources are [Beyond Apparent Paths](../../books/beyond-apparent-paths/README.md) and [The Logical Starting Point of Mathematical Logic and Natural Generation](../the-logical-starting-point-of-mathematical-logic-and-natural-generation/README.md).

[Related research and results](../../topics/generated-arithmetic.md) · [Programme overview](../../README.md) · [Proofs and calculations](https://bookwormseagull1980.github.io/Book-and-Articles/verification.html)
