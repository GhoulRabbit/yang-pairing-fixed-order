# Sharp cuts and a power saving for Yang's eigenvalue conjecture

Zirun Nie · Qiuzhen College, Tsinghua University · Version 6.0 · 27 December 2026

[Paper](paper.pdf) · [Source](paper.tex) · [Research page](https://ghoulrabbit.github.io/yang-pairing-fixed-order/) · [Verification](VERIFICATION.md) · [Lean scope](lean/README.md) · [Version 6.0](https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/v6.0) · [Citation](CITATION.cff) · [Original checksums](https://github.com/GhoulRabbit/yang-pairing-fixed-order/blob/1ab353b8d39fc35e27b6a8d73d2d4aae59e5e1ca/SHA256SUMS)

**Lean 4.37.1.** [`lean-v4.37.1`](https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/lean-v4.37.1) fixes the proof files and toolchain for this check. See [build instructions](lean/README.md) and the [Lean 4.19.0 snapshot](https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/1ab353b8d39fc35e27b6a8d73d2d4aae59e5e1ca). The manuscript remains at version 6.0. Its statements and the scope of the formalization are unchanged. Historical checksums and version-specific scripts apply to the original snapshot.

## Proportional cuts and the seventh and eighth cuts

Theorem 36.1 improves the upper bound in [C. N. Yang's eigenvalue conjecture, Open Quantum Problems B26](https://openquantumproblems.com/p/B26) when the cut, its complement and the number of holes all grow proportionally to the number of orbitals. For unit exterior forms of degrees $p,q$ on $M=p+q+r$ orbitals, write $D(p,q,r)$ for the maximum squared norm of their exterior product. Equivalently this is the largest possible eigenvalue of the $p$-particle density matrix of $p+q$ fermions at trace $\binom{p+q}p$.

For fixed $\eta>0$ and $\min(p,q,r)\ge\eta M$, in every parity, we obtain

$$
D(p,q,r)\le C_\eta M^{-51/200}G(p,q,r)
\quad\text{and hence}\quad
D(p,q,r)\le C'_\eta M^{49/200}Y_{pqr}.
$$

Here $Y_{pqr}$ is the paired value below and $G$ is the entropy bound in [Kuprel's Theorem A](https://github.com/Kuprel/oqm-b26/blob/a217db4d8600002361676c1fa807b57dbf223470/proofs/UNIFORM.md). In proportional degrees $G/Y_{pqr}$ has order $\sqrt M$. Section 36 uses a rotation estimate on any number of copies, two successive selections by quadratic observables and local averages of spin coefficients to reduce the exponent from $1/2$ to $49/200$.

For even $N,M$ the exact Yang values hold at $K=7$ and $K=8$ for every sufficiently large $M$, uniformly for $K\le N\le M$. Theorems 29.1 and 30.1 leave only finitely many parameter pairs at these cuts. The thresholds are existential. Sections 25–28 give rigidity and stability estimates. Section 31 relates the large-dimension problem at fixed degrees to an obstruction on a finite common support. Sections 32–35 give reductions and bounds under block sign symmetries, prescribed local degrees and prescribed residues. In particular, Section 33 gives the Yang upper bound for blocks of at most four orbitals when the subgroups preserving the three input lines generate the full block sign group.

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

[Version 1.0](https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/v1.0) proved the result at fixed order for sufficiently many particles and holes. [Version 2.0](https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/v2.0) gave explicit thresholds, stability and the fourteen-particle result. [Version 3.0](https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/v3.0) reached sixteen particles or 26 orbitals. [Version 4.0](https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/v4.0) reached eighteen particles or 28 orbitals. [Version 5.0](https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/v5.0) added the fifth cut at every size and the twenty-particle case. Version 6.0 retains these results and adds Sections 25–36.

## 费米子约化密度矩阵的最大特征值

第 6 版给出杨振宁猜想在三个次数都与轨道数成正比时的幂次改进。任取固定的正数 η，若切分阶数、剩余粒子数、空穴数都至少为 ηM，最大特征值与配对猜想值之比的上界从 M 的二分之一次幂降至 M 的二百分之四十九次幂。轨道数和粒子数均为偶数时，第七阶与第八阶在充分大的所有轨道数、全部允许粒子数下得到精确值，尚余有限多组参数。另给出局部奇偶、分块定次数与模约束下的结论。

第 5 版给出杨振宁猜想在五阶的任意规模解。粒子数和轨道数均为偶数时，确定五粒子约化密度矩阵最大特征值，并在余下的粒子数和空穴数都至少为二时分类极值态。三阶覆盖全部奇偶情形，四阶覆盖所有奇数维数。偶数粒子与偶数轨道下，粒子数至多 20 或轨道数至多 28 时全阶成立。粒子数和轨道数均为奇数时，相应范围为 19 或 27。一般阶另有显式门槛、等号分类与稳定性估计。完整猜想仍开放。

## Verification and authorship

The [verification guide](VERIFICATION.md) gives the exact checks for the polynomial identities, moment inequalities, equality tests, and determinant signs. The [Lean files](lean/README.md) cover 28 supporting statements. Sections 19–24 and 29–30 include exact polynomial checks. Section 33 uses rational certificates. The power saving is proved analytically. The accompanying small-matrix and exponent checks are separate from the proof.

I asked Astra, an AI assistant from OpenAI, to take the later results reported for B26 as starting points for an attack on Yang's full conjecture. In particular, I wanted to know how much of the remaining finite problem could be settled by combining these results. This led to the comparisons of odd cuts and to the unrestricted fifth-cut problem highlighted in B26. The same aim led us to study the regime in which all three degrees grow together. I thank Astra for selecting the original problem, developing and checking the arguments for the exact cuts and the proportional regime, and preparing the manuscript, Lean files, certificates and verification programs.

## Citation

Zirun Nie (2026). *Sharp cuts and a power saving for Yang's eigenvalue conjecture*. Version 6.0. https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/v6.0
