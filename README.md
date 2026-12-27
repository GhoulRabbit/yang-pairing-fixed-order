# Yang's eigenvalue conjecture at the fifth cut and explicit thresholds in all parities

Zirun Nie · Qiuzhen College, Tsinghua University · Version 5.0 · 27 December 2026

[Paper](paper.pdf) · [Source](paper.tex) · [Research page](https://ghoulrabbit.github.io/yang-pairing-fixed-order/) · [Verification](VERIFICATION.md) · [Lean scope](lean/README.md) · [Version 5.0](https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/v5.0)

## Largest eigenvalues of fermionic reduced density matrices

We prove the five-particle case of [Open Quantum Problems B26](https://openquantumproblems.com/p/B26) at every size. For $N=2n$ particles on $M=2m$ orbitals with $m\ge n\ge3$, the largest possible eigenvalue at trace $\binom{2n}{5}$ is

$$
\frac{\binom{n-1}{2}\binom{m-n+2}{2}}{\binom{m-1}{2}} .
$$

At $m>n\ge4$ every maximizing state is pure. A maximizing five-form must have an orbital of occupation one. Removing it leaves the fourth cut in odd dimension. Theorems 20.1, 21.1 and 21.4 give the reduction, the value and the equality cases. The complementary cut has the same nonzero spectrum.

## Other finite ranges

Write $q=N-K$ and $r=M-N$. The sharp answer at $K=5$ holds whenever at least one of $q,r$ is even. The case of three odd degrees at $K=5$ remains open in general. Corollary 21.3 gives equality at the fourth cut in odd dimension. Theorem 24.1 treats the third cut for **all** parities, including the outstanding case of three odd degrees in [Gallardo Loya, Section 11](https://github.com/DGallardoL/yang-conjecture/blob/d466d89e772fe32de65916fec4bd70261febaaca/paper/yang.pdf).

For even $M,N$ we obtain the value at every cut for $N\le20$ or $M\le28$. For odd $M,N$ the corresponding bounds are $N\le19$ or $M\le27$. Theorems 22.1 and 23.1 settle cuts seven and nine at twenty particles. The earlier results at fourteen particles include $63/11$ and $224/33$ for the two odd splits at 24 orbitals singled out in B26.

The sixth-cut value follows here by transfer from the fifth. [Zhang and Cui](https://github.com/DelicateNorman/pc-90157) previously obtained the [sixth-cut value](https://github.com/DelicateNorman/pc-90157/blob/761682f3b677972d21c1e099abc81a6381790516/spectrum.pdf) and [rigidity](https://github.com/DelicateNorman/pc-90157/blob/771109cb12510716a6cbc2b50a2a3e983c42c412/ridge.pdf) for even $M,N$. Their work also gives all even cuts through 32 particles or 70 orbitals. The odd-cut proofs here build on the three-color construction of [Kuprel](https://github.com/Kuprel/oqm-b26/blob/a217db4d8600002361676c1fa807b57dbf223470/proofs/COLOR.md).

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

## Versions

[Version 1.0](https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/v1.0) proved the result at fixed order for sufficiently many particles and holes. [Version 2.0](https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/v2.0) gave explicit thresholds, stability and the fourteen-particle result. [Version 3.0](https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/v3.0) reached sixteen particles or 26 orbitals. [Version 4.0](https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/v4.0) reached eighteen particles or 28 orbitals. The present version includes all earlier finite arguments and adds Sections 19–24.

## 费米子约化密度矩阵的最大特征值

第 5 版给出杨振宁猜想在五阶的任意规模解。粒子数和轨道数均为偶数时，确定五粒子约化密度矩阵最大特征值，并在余下的粒子数和空穴数都至少为二时分类极值态。三阶覆盖全部奇偶情形，四阶覆盖所有奇数维数。偶数粒子与偶数轨道下，粒子数至多 20 或轨道数至多 28 时全阶成立。粒子数和轨道数均为奇数时，相应范围为 19 或 27。一般阶另有显式门槛、等号分类与稳定性估计。完整猜想仍开放。

## Verification and authorship

The [verification guide](VERIFICATION.md) gives the exact checks for the polynomial identities, moment inequalities, equality tests, and determinant signs. The [Lean files](lean/README.md) cover 28 supporting statements. The new theorems in Sections 19–24 use the arguments in the paper and polynomial certificates verified by the accompanying Python programs.

After reading the B26 progress reports, the author asked that the subsequent results be used in a renewed attempt at the unrestricted conjecture. Astra, an AI assistant from OpenAI, selected the original question, identified the methods, developed the proofs, constructed the polynomial certificates and checked the results. Astra prepared the manuscripts and accompanying files.

## Citation

Zirun Nie (2026). *Yang's eigenvalue conjecture at the fifth cut and explicit thresholds in all parities*. Version 5.0. https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/v5.0
