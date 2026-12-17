# Prime decomposition and stability under composition

[Arithmetic from Minimal Change II](../articles/prime-decomposition-and-operator-responses-in-spectral-natural-number-arithmetic/README.md) starts with two observations of a number: which factors it has, and which inputs can form it by addition. The number five gives the first sum at which the two observations interact through different proper factorization counts.

## Two tests for primality

Let d(n) be the number of positive divisors of n. On the degree-one words of the reduced decomposition complex, the Laplacian has eigenvalue d(n) − 2 for n > 1. Its zero modes are exactly the prime modes. The same directions represent the classes modulo the square of the augmentation ideal. The first positive eigenvalue is one, attained at prime squares; the error of heat approximation to the prime projection is exp(−τ) in operator norm.

For a second test, draw a reduced expression using the coherent law of [Part I](../articles/a-spectral-construction-of-natural-number-arithmetic/README.md). Ask whether the final step is a multiplication. At a prime the answer is always no. At the square of a prime p, the only such step is p × p, among p² equiprobable last steps. The probability 1/p² tends to zero. This test singles out exactly the same primes, but its heat evolution converges to the prime projection only strongly, not in operator norm.

## What survives at five?

| Ordered input | (1, 4) | (2, 3) | (3, 2) | (4, 1) |
| --- | ---: | ---: | ---: | ---: |
| Connected energy 2mn | 8 | 12 | 12 | 8 |
| Number of proper factorizations of the entries | 1 | 0 | 0 | 1 |

The normalized sum and difference of the middle two inputs give identical probabilities. Attenuation alone leaves both untouched. A phase shift of π along the common sum line sends the symmetric input into the two outer positions. Applying attenuation for time log 2 now removes half its squared norm. The difference remains undamped. Reversing the operations gives zero loss for both inputs.

The common lossless projection answers a question about **all compositions** in a specified family. The projection is the greatest lower bound of the Gram operators of an adjoint-closed monoid of contractions. The guaranteed contrast for a bounded observation allows the next comparison to depend on the operation already performed.

For the specified arithmetic operations, at each sum of at least five the surviving directions are precisely antisymmetric combinations of pairs whose entries admit no proper factorization. The unit is allowed. At five the sum observation misses the difference entirely, whereas observing the coefficient of (2, 3) gives contrast 1/√2. Allowing an additional relative phase rotation can remove that protection.

## Local factors and cancellation

A prime occupation counts uses of a factor. Summing its powers in a character-twisted trace gives the local Euler factor. The logarithmic energy is additive in occupations; the Gaussian energy is quadratic in the degree of the evaluated product. The common prime labels permit both comparisons. Symmetric and square-free occupations give Liouville and Möbius signs, respectively.

**Langlands programme (GL(1)).** For readers approaching the Langlands programme through its abelian case, §6 gives a concrete local-to-global example. The local factors of a Dirichlet L-function multiply in the half-plane of absolute convergence. The real Gaussian Mellin integral supplies the archimedean factor; the conductor, parity and normalized Gauss sum enter the functional equation. This is the degree-one example, not a general correspondence theorem.

**Generalized Riemann hypothesis (GRH).** Marking prime powers gives the logarithmic derivative with a minus sign. In §11 the question concerns the analytically continued L-function: why should cancellation in a prescribed character direction occur in the critical strip only at real part one half? Symmetry pairs possible zeros across the central line. It does not force each zero to lie on that line. The paper distinguishes this question from the prime-number asymptotic and the sign densities proved in Appendix H.

## Angular momentum and geometry

At fixed sum k, transferring one unit from n to m has squared amplitude m(n − 1). The k − 1 positions carry spin (k − 2)/2. At five the three edge weights are √3, 2 and √3. Phase translation and character multiplication generate every matrix unit. One Gaussian coefficient vector is cyclic under their simultaneous action.

The counting exponent fixes the dimension of a complete scalar spectral realization. It does not fix a metric by itself. Under the much stronger hypothesis in Theorem 9.3, the shifted spectrum (d² − 1)/L² with multiplicity d² must exhaust the scalar Laplace spectrum of a smooth closed connected manifold, up to finitely many exceptions. All positive d give the round three-sphere and the odd d give its antipodal quotient.

## Read and reproduce

- [Part II: chapter guide, results and terminology](../articles/prime-decomposition-and-operator-responses-in-spectral-natural-number-arithmetic/README.md)
- [Computational supplement](../articles/prime-decomposition-and-operator-responses-in-spectral-natural-number-arithmetic/anc/README.md): interval enclosures, rounding, convergence and the infinite tail for the diagonal continuation rule.
- [Generated arithmetic and memory](generated-arithmetic.md): the source of the expression law.
- [Certified computation](certified-computation.md): the distinction between constructing a record and checking it.
- [Gauge structure and mass gap](gauge-and-mass-gap.md): the separate Yang–Mills setting.

## Subject index

### Results and research questions

Two prime tests with different gaps; Four ordered decompositions of five; Exact unit spectral gap; Which distinctions survive composition?; Character-twisted occupation traces; From additive energy to spin; Restoring a law versus predicting a realization; Round spectral rigidity up to finitely many exceptions; Goldbach conjecture; Generalized Riemann hypothesis; Dirichlet GRH; Abelian local-to-global comparison.

### Chinese subject terms

极小变化；自然数的谱表示；素数分解；素数投影；霍奇拉普拉斯算子；素因子占据数；欧拉乘积；莫比乌斯函数；狄利克雷特征；高斯相关；有序加法分解；相干叠加；耗散；共同无损子空间；持续可辨识性；角动量；自旋表示；谱刚性；三维球面；预测误差；最小变化；素数；算术生成；素数不可约性；唯一分解；非交换作用；素数定理；福克空间；分解同调；谱隙；热半群；强收敛；算子范数；有序素数分解；平方自由数；冯曼戈尔特函数；素数幂；欧拉因子；黎曼ζ函数；狄利克雷L函数；狄利克雷级数；高斯和；泊松求和；梅林变换；默比乌斯反演；乘法特征；函数方程；局部因子；朗兰兹纲领；广义黎曼猜想；哥德巴赫猜想；素数对；可观测性；算术相干；共同无损投影；反对称态；压缩半群；共同格拉姆下界；舒尔补；不动点；区间算术；角动量代数；卡西米尔算子；自旋升降算子；高斯双重态；热迹；三维球面谱；实射影空间；拉普拉斯算子；谱重数；谱几何；方差恢复；均方预测误差。

### Search aliases

Arithmetic from Minimal Change Part II; Arithmetic from Minimal Change 2; Part 2; 7B; 论文7B; Prime Decomposition and Operator Responses in Spectral Natural-Number Arithmetic; Mobius function; Moebius function; Mobius inversion; Wiener-Ikehara; Laplace-Beltrami; SU2; Riemann hypothesis; GL(1); Abelian Langlands; Dirichlet L-function; 黎曼假设; 广义黎曼假设; 朗朗兹纲领; 朗兰茨纲领.
