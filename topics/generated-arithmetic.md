# From reversible change to arithmetic identity

Adding one to six gives seven. It makes no difference whether the six was obtained by addition or multiplication. In a measurement of the time, displacement or energy associated with its formation, the same substitution may matter. [Arithmetic from Minimal Change I](../articles/a-spectral-construction-of-natural-number-arithmetic/README.md) studies when each description suffices.

## How to read the construction

| Question | Mathematical comparison | Part I, printed pages |
| --- | --- | --- |
| What does a change have in common with another change? | The difference of independent increments versus the response of several inputs to one increment | 1–19 |
| Where does a discrete order come from? | Local and integral correlation scales, constant preservation and the Neumann heat response | 19–29 |
| How can a mode act on another mode? | Pointwise multiplication and composition of oriented circle maps | 29–51 |
| Which expressions share one value? | Evaluation of ordered trees, the induced congruence and conditional probabilities | 51–76 |
| Can a later reading recover a hidden difference? | Parent–child incidence, evolution, compression and memory | 76–105 |
| How much information does a finite record certify? | Scalar precision, finite support and Hilbert norm error | 105–118 |

## Correlation, order and composition

Drawing two increments independently and subtracting them gives the autocorrelation law. For symmetric increments their difference has the same law as their sum. Comparing how several inputs respond to a **single** increment instead gives a Gram kernel. Its minimum real rank is two in the class of faithful irreducible orthogonal actions of nontrivial compact connected Lie groups with nontrivial weakly continuous symmetric convolution semigroups on their Lie algebras. The equality case selects a rotation plane and a Gaussian tangent law up to scale.

The local and integral correlation scales fix an interval. Within the separated, nondegenerate homogeneous local boundary class, preserving constants selects the Neumann operator. Its heat response orders the modes. After orientation, multiplying two circle maps pointwise adds their winding degrees; composing the maps multiplies them. Modulation by the first positive mode is successor. These operations produce an ordered semiring with recursion and unique factorization.

The two modes of degrees two and three are orthogonal. Their responses to a common increment nevertheless have normalized correlation rate six. This rate is the degree of the composition and half the excess energy of the pointwise product: 5² − 2² − 3² = 12.

## Four, six and seven

**At four:** the four last steps 1 + 3, 3 + 1, 2 + 2 and 2 × 2 are equally likely for the coherent law. They lead to six ordered trees. Uniform sampling of trees would give multiplication probability 1/6 rather than 1/4. The Gaussian mass of four is the same in both comparisons.

**At six:** a tree has five operations with probability 5/7 and four with probability 2/7. Conditional on the value, independent increments of variance t give a Gaussian mixture with fourth cumulant 30t²/49. Two trials using the same tree but fresh increments have uncorrelated displacements. Their squared displacements have covariance 10t²/49. Conditioning on the length removes the dependence.

**At seven:** two positive preparations built from the trees of six can have equal norm and identical initial value coefficients. When those trees are used to form seven, a difference appears in the unit coefficient. Measuring the value of the sum and following the evolution of its constituents are different experiments.

## When is a value sufficient?

Write Q for the value observation, V for its adjoint, R for the assembly operator and T(s) for the compression of the evolution to value coordinates. Comparing an uninterrupted run of duration 2s with a run in which the state is prepared again from its value at time s gives the identity

> ⟨a, [T(2s) − T(s)²]a⟩ = ‖(I − VQ) exp(−sR) Va‖².

The difference measures exactly the part discarded halfway through. The weighted incidence form is nonnegative, and the total Gaussian mass at a value bounds its contribution to the trace even when that value has many expressions. A visible coefficient can grow from zero while the total norm decreases.

For each strictly positive conditional law and each positive time some initial preparations agree on all value coefficients yet disagree later. The pair may depend on the time. The entire family of compressed operators determines the memory kernel. Its integral measures the supremum of possible reductions in quadratic cost at a prescribed observation; the first moment determines whether this supremum is attained.

## Continue reading

- [Arithmetic from Minimal Change I: The Spectral Formation of Natural Numbers](../articles/a-spectral-construction-of-natural-number-arithmetic/README.md): the construction, theorem guide, complete abstract and citation.
- [Arithmetic from Minimal Change II: Prime Decomposition and Stability under Composition](../articles/prime-decomposition-and-operator-responses-in-spectral-natural-number-arithmetic/README.md): the difference between immunity to loss and observability.
- [Prime decomposition and persistence](prime-operators.md): why the two orders of 2 + 3 make a useful test.
- [Lean library and theorem index](https://doi.org/10.5281/zenodo.23254521): the scope of the accompanying formal proofs.

## Subject index

### Results and research questions

How can arithmetic arise from change?; When can equal values be substituted?; Orthogonal modes with correlated increments; A Gaussian mixture at six; Four last steps and six trees; Unique factorization of natural modes; Recovering memory from compressed observations; Nonautonomy at every positive assembly time; Gaussian control of infinite expression families; When is the least assembly cost attained?.

### Chinese subject terms

最小变化；自然数的谱构造；算术身份；可逆变化；内生相关；共同增量；高斯卷积半群；相关尺度；诺伊曼谱；圆周映射；绕数；调制与级联；有序半环；后继与递归；素数不可约性；唯一分解；算术表达式树；生成历史；相位纤维；相干形成；条件概率；条件熵；共同变化响应；详细平衡；迹类算子；观测与耗散；记忆核；舒尔补；算术扩张；谱逼近；Lean 形式化；皮亚诺算术；高斯选择；最小联合秩；自然数构造；算术生成；生成关系；高斯自相关；谱算术；高斯热核；复合律；稳定关系；有限相关窗；诺伊曼边界条件；谱模；连续与离散；圆周自同态；乘法级联；表达式计数；形成长度；等值替换；条件方差；条件期望；混合高斯分布；四阶累积量；算子压缩；自伴算子；观测子空间；非自治性；记忆方程；记忆效应；算术动力学；非马尔可夫动力学；极小二次代价；算术基本定理；最小变化生成自然数。

### Search aliases

Arithmetic from Minimal Change Part I; Arithmetic from Minimal Change 1; Part 1; 7A; 论文7A; A Spectral Construction of Natural-Number Arithmetic; Mori-Zwanzig; Levy-Khintchine; Gaussian autocorrelation; spectral arithmetic; expression fibers; Neumann eigenfunctions; Lean 4.
