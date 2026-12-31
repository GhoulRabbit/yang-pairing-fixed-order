# Yang's eigenvalue conjecture for even cuts and families of odd cuts

Zirun Nie · Qiuzhen College, Tsinghua University · Version 8.0, 31 December 2026

[Paper](https://ghoulrabbit.github.io/yang-pairing-fixed-order/paper.pdf) · [Repository PDF](paper.pdf) · [Source](paper.tex) · [Paper page](https://ghoulrabbit.github.io/yang-pairing-fixed-order/) · [Version 8.0](https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/v8.0) · [Version 7.0](https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/v7.0) · [Version 6.0](https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/v6.0) · [Version 5.0](https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/v5.0) · [Version 4.0](https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/v4.0) · [Version 3.0](https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/v3.0) · [Version 2.0](https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/v2.0) · [Version 1.0](https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/v1.0) · [Lean 4.37.1](https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/lean-v4.37.1)

We prove Yang’s formula at every nontrivial even cut for sufficiently large even particle and hole counts. For odd cuts we obtain the exact maximum and all maximizers near infinitely many proportions, including equal thirds. The ranges extend beyond the square-root scale.

## Problem and results

What is the largest eigenvalue of a fermionic K-particle reduced density matrix at trace binomial(N,K)? Which states attain it?

Sort K/2, (N−K)/2 and (M−N)/2 as positive integers r ≤ s ≤ t. If s is sufficiently large, the maximum equals (r+s)!(s+t)!(t+r)! divided by r!s!t!(r+s+t)!. All maximizing states are pure flat pairing states in a unitary frame.

At the odd cut K = 2r + 1 with N = 4r + 2 particles and M = 6r + 2 orbitals, the exact maximum for large r is (2r)!³ divided by r!³(3r)!. Every maximizing state is pure, with two occupied orbitals and a flat pairing state on their complement.

For degrees 2r + 1, 2s + 1, 2t in any order, write m = r + s + t. Fix an integer j ≥ 3, put c = tan²(π/(2j)), a = (1−c)/2, and fix 0 &lt; δ &lt; 1/4800. Theorem 38.1 gives the paired value for large m whenever |r−am| + |s−am| + |t−cm| ≤ m^(1/2+δ). Corollary 38.4 classifies the states.

Zhao and Yu proved the result for large r and s ≤ C r². Theorem 37.1 uses their concentration, transfer and rigidity arguments with a bound independent of s. A second argument reaches the cubic range and joins Theorem 1.1.

For even particle and orbital counts the fifth cut is sharp at every size, and the seventh and eighth cuts are sharp for sufficiently many orbitals. The general odd problem remains open.

## 杨振宁最大特征值猜想的偶数切分与无穷多族奇数切分

切分阶数、剩余粒子数和空穴数全为正偶数时，只要中位数充分大，杨氏配对公式就精确成立。第八版处理其中两项为奇数的情形。在三等分及另外无穷多组比例附近，证明了精确最大值和全部取等者。范围超过平方根尺度。一般内部比例给出显式常数上界。

## Problem sources and related work

- [Open Quantum Problems B26](https://openquantumproblems.com/p/B26)
- [Zhao and Yu, Sharp Yang bounds for growing even fermionic cuts, v2](https://github.com/trzstony/yang-even-cuts/blob/f514d0846b9cd2a45988037b82f3c733e3a9b8cc/Yang-B26.pdf)
- [Sharp cuts and a power saving for Yang’s eigenvalue conjecture, v6](https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/v6.0)
- [Zhang and Cui, explicit finite ranges in 72 orbitals](https://github.com/DelicateNorman/pc-90157/tree/5bdf6fdf69f0eb2c3ae35518a8f158aad21d5afb)

## Supplementary files

- [VERIFICATION.md](VERIFICATION.md)
- [blocks.json](blocks.json)
- [certificates.json](certificates.json)
- [certificates.py](certificates.py)
- [certificates.txt](certificates.txt)
- [check-cones.txt](check-cones.txt)
- [check-equality.txt](check-equality.txt)
- [check-fifth-equality.txt](check-fifth-equality.txt)
- [check-odd4.txt](check-odd4.txt)
- [checks.py](checks.py)
- [checks.txt](checks.txt)
- [checks20.txt](checks20.txt)
- [checks5.txt](checks5.txt)
- [color_check.py](color_check.py)
- [color_check.txt](color_check.txt)
- [edge4.json](edge4.json)
- [eq-rays.json](eq-rays.json)
- [fifth-equality.json](fifth-equality.json)
- [finite-5.json](finite-5.json)
- [finite-7.json](finite-7.json)
- [finite-checks.txt](finite-checks.txt)
- [four-cones.json](four-cones.json)
- [identities.py](identities.py)
- [identities.txt](identities.txt)
- [lean/README.md](lean/README.md)
- [lean/Yang.lean](lean/Yang.lean)
- [lean/Yang/Counts.lean](lean/Yang/Counts.lean)
- [lean/Yang/Exchange.lean](lean/Yang/Exchange.lean)
- [lean/Yang/Gaps.lean](lean/Yang/Gaps.lean)
- [lean/Yang/Gram.lean](lean/Yang/Gram.lean)
- [lean/Yang/Pair.lean](lean/Yang/Pair.lean)
- [lean/Yang/Transfer.lean](lean/Yang/Transfer.lean)
- [lean/checked-sources.sha256](lean/checked-sources.sha256)
- [lean/lakefile.toml](lean/lakefile.toml)
- [lean/lean-toolchain](lean/lean-toolchain)
- [lean/verification-4.37.1.json](lean/verification-4.37.1.json)
- [lean/verification.txt](lean/verification.txt)
- [lean/verify-4.37.1.py](lean/verify-4.37.1.py)
- [lean/verify.py](lean/verify.py)
- [ledger.json](ledger.json)
- [ninth-11-check.txt](ninth-11-check.txt)
- [ninth-11.json](ninth-11.json)
- [orbitals24.json](orbitals24.json)
- [orbitals26.json](orbitals26.json)
- [orbitals28.json](orbitals28.json)
- [parity-results.txt](parity-results.txt)
- [particles16-5.json](particles16-5.json)
- [particles16-7.json](particles16-7.json)
- [particles18-5.json](particles18-5.json)
- [particles18-7.json](particles18-7.json)
- [particles18-9.json](particles18-9.json)
- [particles20-4.json](particles20-4.json)
- [particles20-5.json](particles20-5.json)
- [rawdual0.json.gz](rawdual0.json.gz)
- [rawdual2.json.gz](rawdual2.json.gz)
- [reduction.json](reduction.json)
- [reverse-dual.json.gz](reverse-dual.json.gz)
- [reverse-map.json.gz](reverse-map.json.gz)
- [reverse-results.txt](reverse-results.txt)
- [reverse_channels.py](reverse_channels.py)
- [reverse_tests.py](reverse_tests.py)
- [rotation/check_beyond_powers.py](rotation/check_beyond_powers.py)
- [rotation/check_beyond_powers.txt](rotation/check_beyond_powers.txt)
- [rotation/check_fifth.py](rotation/check_fifth.py)
- [rotation/check_fifth.txt](rotation/check_fifth.txt)
- [rotation/check_moment.py](rotation/check_moment.py)
- [rotation/check_moment.txt](rotation/check_moment.txt)
- [rotation/check_quarter.py](rotation/check_quarter.py)
- [rotation/check_quarter.txt](rotation/check_quarter.txt)
- [rotation/check_sixth.py](rotation/check_sixth.py)
- [rotation/check_sixth.txt](rotation/check_sixth.txt)
- [seventh-13-check.txt](seventh-13-check.txt)
- [seventh-13.json](seventh-13.json)
- [third-odd-check.txt](third-odd-check.txt)
- [third-odd.json](third-odd.json)
- [uniform7-results.txt](uniform7-results.txt)
- [verify_16.py](verify_16.py)
- [verify_18.py](verify_18.py)
- [verify_20.py](verify_20.py)
- [verify_20_four.py](verify_20_four.py)
- [verify_24.py](verify_24.py)
- [verify_26.py](verify_26.py)
- [verify_28.py](verify_28.py)
- [verify_arc.py](verify_arc.py)
- [verify_cones.py](verify_cones.py)
- [verify_equality.py](verify_equality.py)
- [verify_fifth_equality.py](verify_fifth_equality.py)
- [verify_finite.py](verify_finite.py)
- [verify_ninth_11.py](verify_ninth_11.py)
- [verify_odd4.py](verify_odd4.py)
- [verify_parity.py](verify_parity.py)
- [verify_reduction.py](verify_reduction.py)
- [verify_reverse.py](verify_reverse.py)
- [verify_seventh_13.py](verify_seventh_13.py)
- [verify_third_odd.py](verify_third_odd.py)
- [verify_uniform7.py](verify_uniform7.py)
- [Git attributes](repository-attributes.txt)
- [Repository .gitattributes](https://github.com/GhoulRabbit/yang-pairing-fixed-order/blob/v8.0/.gitattributes)

## Verification

Lean covers 28 supporting statements from earlier versions. The even theorem in Section 37 and the weighted inequality, transport and equality cases in Section 38 are analytic.

## Search terms

- Yang conjecture fermionic reduced density matrix largest eigenvalue odd cut equal thirds
- fermion pairing even order growing degrees maximum equality cases
- 杨振宁猜想 费米子 约化密度矩阵 最大特征值 奇数阶

## Citation

Zirun Nie. Yang's eigenvalue conjecture for even cuts and families of odd cuts. Preprint, version 8.0, 31 December 2026. https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/v8.0

[Citation file](CITATION.cff) · [File checksums](SHA256SUMS)

```bibtex
@misc{Nie2026YangPairingFixedOrder,
  author = {Nie, Zirun},
  title = {{Yang's eigenvalue conjecture for even cuts and families of odd cuts}},
  year = {2026},
  note = {Preprint, version 8.0},
  url = {https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/v8.0}
}
```
