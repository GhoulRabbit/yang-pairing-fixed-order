# Explicit thresholds for Yang's eigenvalue conjecture in all parities

Zirun Nie · Qiuzhen College, Tsinghua University · Version 4.0 · 27 December 2026

[Paper](paper.pdf) · [Source](paper.tex) · [Research page](https://ghoulrabbit.github.io/yang-pairing-fixed-order/) · [Verification](VERIFICATION.md) · [Version 3.0](https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/v3.0) · [Version 2.0](https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/v2.0) · [Version 1.0](https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/v1.0)

## Largest eigenvalues of fermionic reduced density matrices

How large can the top eigenvalue of a fermionic reduced density matrix be? C. N. Yang’s conjecture is recorded as [Open Quantum Problems B26](https://openquantumproblems.com/p/B26). Equivalently, one asks for the largest squared norm of an exterior product of two unit forms.

## All cuts through eighteen particles or 28 orbitals

For even particle and orbital counts we prove the conjectured maximum for every cut if $N\le18$ or $M\le28$. In particular, Theorem 17.1 gives the sharp value for eighteen particles, every even $M=2m\ge18$ and $1\le K=2k+\tau\le18$, with $\tau\in\{0,1\}$. With trace $\binom{18}K$ the value is

$$
\frac{\binom{9-\tau}k\binom{m-9+k}k}{\binom{m-\tau}k}.
$$

At cut nine, rotating a maximizing pair in its two-dimensional span gives 78 independent linear relations after averaging. The [three polynomial certificates](VERIFICATION.md#polynomial-certificates-for-eighteen-particles) first give cut nine, then five and seven. For 28 orbitals Theorem 18.1 uses [eleven additional identities](VERIFICATION.md#comparisons-in-28-orbitals) in seven stages.

## All cuts through 26 orbitals

For every even particle count and every even dimension up to 26, we determine the maximum at every cut. [Ten identities](VERIFICATION.md#comparisons-in-26-orbitals) prove Theorem 16.1, the result in 26 orbitals. For eighteen particles the exact values at cuts five, seven and nine are 70/11, 98/11 and 980/99. The first value uses both of the other bounds.

## Sixteen fermions in every even dimension

Theorem 15.1 gives the sharp answer for every $N=16$, even $M=2m\ge16$ and $1\le K=2k+\tau\le16$, where $\tau\in\{0,1\}$. With the trace normalized to $\binom{16}K$, the answer is

$$
\frac{\binom{8-\tau}k\binom{m-8+k}k}{\binom{m-\tau}k}.
$$

Two [polynomial identities](VERIFICATION.md#polynomial-certificates-for-sixteen-particles) treat cut five in every even dimension from 26 and cut seven from 24. Theorem 14.1 and the earlier results through 22 orbitals complete the two ranges. The combined result covers every cut when $N$ and $M$ are even and either $N\le16$ or $M\le26$.

## Fourteen fermions in every even dimension

For $N=14$ and every even $M=2m\ge14$, Theorem 13.1 gives the sharp answer at all $1\le K\le14$. With $K=2k+\tau$, $\tau\in\{0,1\}$, and trace $\binom{14}K$, the answer is

$$
\frac{\binom{7-\tau}k\binom{m-7+k}k}{\binom{m-\tau}k}.
$$

This resolves both odd cuts at $(N,M)=(14,24)$ highlighted in B26, giving $63/11$ at $K=5$ and $224/33$ at $K=7$. The [integer certificates](VERIFICATION.md#polynomial-certificates-for-fourteen-particles) treat every even $M\ge24$ at once. The proof uses [Kuprel's three-color method](https://github.com/Kuprel/oqm-b26/blob/a217db4d8600002361676c1fa807b57dbf223470/proofs/COLOR.md) and his bounds through 22 orbitals. Together with the earlier results through twelve particles, this covers all even particle counts through fourteen in every even dimension. Yang's states attain the claimed values. Theorem 13.1 makes no uniqueness assertion.

## All cuts in 24 orbitals

Theorem 14.1 proves the formula for all reductions at every even particle number in 24 orbitals. The argument uses [eight exact identities](VERIFICATION.md#three-color-comparisons-in-24-orbitals) and the two fourteen-particle certificates of [version 2.0](https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/v2.0). The new result gives attaining states and makes no uniqueness assertion.

## Growing order and arbitrary parities

Let $K=2k+\tau\ge2$ with $\tau\in\{0,1\}$, $a=\lfloor(N-K)/2\rfloor$ and $b=\lfloor(M-N)/2\rfloor$. Normalize the $K$-particle density matrix of $N$ fermions on $M$ orbitals to have trace $\binom NK$. Under the explicit condition

$$
\min(a,b)\ge 10^{23}k^3(1+\tau\log k)
$$

the largest possible eigenvalue is

$$
Y(k,a,b)=\frac{(k+a)!\,(k+b)!\,(a+b)!}{k!\,a!\,b!\,(k+a+b)!}.
$$

The condition allows the order to grow and places no restriction on the filling fraction. Theorem 1.1 gives the maximizing pure states and all maximizing input pairs. Corollary 12.1 classifies mixed maximizers. Theorems 10.2 and 11.2 give explicit losses for an unpaired component at even order and a missing occupied orbital at odd order.

This gives the explicit threshold for odd order requested in B26. The general finite conjecture remains open. For three even degrees, [Zhang and Cui](https://github.com/DelicateNorman/pc-90157) give a substantially smaller constant at cubic order.

## Relation to the first version

[Version 1.0, 17 December 2026](https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/v1.0) was titled *Yang's eigenvalue conjecture for fixed order and sufficiently many particles and holes*. Its threshold depended on the order without an explicit formula. The present proof replaces the de Finetti step by a quantitative transfer comparison and a bound on sums of eigenvalues obtained from commuting moments. It retains the critical-pair and singleton arguments with new uniform estimates. The earlier odd and even deficit results are recovered in Theorems 11.2 and 10.2.

## 费米子约化密度矩阵的最大特征值

杨振宁的高阶最大特征值猜想问，给定轨道数、粒子数和约化阶数时，费米子约化密度矩阵的最大特征值能有多大。第 2 版给出奇数阶和偶数阶的显式门槛，允许阶数随粒子、空穴数增长。在此范围内，文中分类全部极值纯态和混态，并定量控制偏离配对空间或满占据轨道时的损失。另一个结果覆盖十四个费米子、任意偶数个轨道、全部约化阶数。两份多项式证书解决了 B26 列出的 24 轨道下五阶和七阶两例，并将结论推广到任意更大的偶数维数。在十四粒子范围内给出精确极值和达到极值的配对态，未分类全部等号情形。第 3 版又证明了十六粒子在任意偶数维数下的全部约化阶数，以及 24 和 26 轨道下所有偶数粒子数的全部约化阶数。第 4 版进一步处理十八粒子的任意偶数维数，以及 28 轨道下的全部偶数粒子数。对中间的九阶切分，极大化对在其二维张成空间内作酉变换，平均后给出 78 条独立关系。任意有限参数下的完整问题仍开放。

## Verification and authorship

The [verification guide](VERIFICATION.md) describes seven polynomial certificates and twenty-nine fixed-dimension identities for Theorems 13.1–18.1, 44 rational examples for the transfer argument, determinant and complex matrix tests, and the scope of the 28 supporting Lean statements.

After reading the B26 progress reports, the author asked that the subsequent results be used in a renewed attempt at the unrestricted conjecture. Astra, an AI assistant from OpenAI, selected the original question, identified the methods, developed the proofs, constructed the polynomial certificates and checked the results. Astra prepared the manuscripts and accompanying files.

## Citation

Zirun Nie (2026). *Explicit thresholds for Yang's eigenvalue conjecture in all parities*. Version 4.0. https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/v4.0
