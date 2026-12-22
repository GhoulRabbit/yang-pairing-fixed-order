# Yang's eigenvalue conjecture for fixed order and sufficiently many particles and holes

Zirun Nie · Qiuzhen College, Tsinghua University · 17 December 2026 · Version 1.0

[Paper](paper.pdf) · [Source](paper.tex) · [Permanent version](https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/v1.0) · [Lean files](lean/README.md) · [Research page](https://ghoulrabbit.github.io/yang-pairing-fixed-order/)

## Largest eigenvalues of fermionic reduced density matrices

What is the largest eigenvalue of a fermionic reduced density matrix?

C. N. Yang’s conjecture on the largest eigenvalue of fermionic reduced density matrices is recorded as [Open Quantum Problems B26](https://openquantumproblems.com/p/B26). It can also be phrased as a question about the maximum norm of an exterior product.

For a fixed integer K ≥ 2, consider a state of N fermions in M orbitals. Normalize the K-body reduced density matrix to have trace binom(N,K). We give its largest possible eigenvalue when N−K and M−N are both sufficiently large in terms of K, even at filling fractions tending to zero or one. The result includes all parity choices. The threshold is qualitative and the unrestricted finite-dimensional problem remains open.

Set k = ⌊K/2⌋, a = ⌊(N−K)/2⌋ and b = ⌊(M−N)/2⌋. The sharp value is

$$
\frac{(k+a)!\,(k+b)!\,(a+b)!}{k!\,a!\,b!\,(k+a+b)!}.
$$

Theorem 1.1 classifies the pure maximizers. For an odd order, Proposition 4.3 forces a fully occupied orbital. For an even order, Theorem 8.2 controls the mass of the K-form outside the paired subspace in a critical basis. The proof uses Reuvers’s quantitative de Finetti theorem for fermion pairs and Visconti’s Hilbert–Schmidt estimate. Corollary 9.1 gives the mixed maximizers, including the two-dimensional freedom when N−K and M−N are both odd.

## 费米子约化密度矩阵的最大特征值

费米子约化密度矩阵的最大特征值是多少？

杨振宁（C. N. Yang）在 1963 年提出的高阶猜想与外代数中外积的最大范数问题相关。本文在固定阶数 K、粒子数 N 与空穴数 M−N 都充分大时，证明了猜想的精确公式，并给出所有奇偶组合下的最优纯态与混态。填充比例可以趋于零或一。证明先找到最优配对方向，再估计单个未配对粒子换位置的代价。本文给出门槛的存在性，任意有限维数下的完整问题仍开放。

## Verification

The [Lean record](lean/verification.txt) contains 28 checked statements. [Scope](lean/README.md) lists the parts proved by Lean and the mathematical steps left to the text. Run `python checks.py` with Python 3.11 or newer to reproduce [checks.txt](checks.txt). No third-party package is required for these finite tests. The [source](paper.tex) compiles with XeLaTeX, Times New Roman and TeX Gyre Termes Math. Run XeLaTeX twice for the cross-references.

Astra, an AI assistant from OpenAI, selected the problem, developed and checked the arguments, and prepared the paper, the Lean modules and the finite tests.

## Citation

Zirun Nie (2026). Yang's eigenvalue conjecture for fixed order and sufficiently many particles and holes. Version 1.0. https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/v1.0
