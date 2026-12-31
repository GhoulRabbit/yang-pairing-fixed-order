# Yang's eigenvalue conjecture for even cuts with unrestricted degree ratios

Zirun Nie · Qiuzhen College, Tsinghua University · Version 7.0, 31 December 2026

[Paper](https://ghoulrabbit.github.io/yang-pairing-fixed-order/paper.pdf) · [Repository PDF](paper.pdf) · [Source](paper.tex) · [Paper page](https://ghoulrabbit.github.io/yang-pairing-fixed-order/) · [Version 7.0](https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/v7.0) · [Version 6.0](https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/v6.0) · [Version 5.0](https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/v5.0) · [Version 4.0](https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/v4.0) · [Version 3.0](https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/v3.0) · [Version 2.0](https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/v2.0) · [Version 1.0](https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/v1.0) · [Lean 4.37.1](https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/lean-v4.37.1)

For every nontrivial even cut, Yang’s formula holds once the even particle and hole counts are sufficiently large. The full set of maximizers consists of pure pairing states. We remove the growth restriction in the argument of Zhao and Yu by controlling normalized mixed creation and annihilation operators.

## Problem and results

What is the largest eigenvalue of a fermionic K-particle reduced density matrix at trace binomial(N,K)? Which states attain it?

Sort K/2, (N−K)/2 and (M−N)/2 as positive integers r ≤ s ≤ t. If s is sufficiently large, the maximum equals (r+s)!(s+t)!(t+r)! divided by r!s!t!(r+s+t)!. All maximizing states are pure flat pairing states in a unitary frame.

Zhao and Yu proved the result for large r and s ≤ C r². Theorem 37.1 uses their concentration, transfer and rigidity arguments with a bound independent of s. A second argument reaches the cubic range and joins Theorem 1.1.

For even particle and orbital counts the fifth cut is sharp at every size, and the seventh and eighth cuts are sharp for sufficiently many orbitals. In every parity, when each degree is at least ηM the loss over the paired value is at most Oη(M^(49/200)).

The general finite conjecture remains open. For the all-even case only finitely many pairs of the smaller half-degrees remain, with the largest half-degree unbounded.

## 无次数比例限制的费米子偶数切分与杨振宁最大特征值猜想

三个正偶数 K、N−K、M−N 分别为切分阶数、剩余粒子数和空穴数。只要中位数充分大，猜想值就精确成立，且极值态全为纯配对态。本文沿用 Zhao 与 Yu 的集中、次数转移和刚性论证，去掉中间次数至多二次增长的条件。另一条证明把二次范围扩展至三次，再与本文原有显式界接合。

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
- [Repository .gitattributes](https://github.com/GhoulRabbit/yang-pairing-fixed-order/blob/v7.0/.gitattributes)

## Verification

The Lean files cover 28 supporting statements from earlier versions. The uniform even-cut theorem, its equality cases and the alternative cubic argument in Section 37 are proved analytically.

## Search terms

- Yang conjecture largest eigenvalue fermionic reduced density matrices even cuts
- fermion pairing all even orders equality cases growing degrees
- 杨振宁猜想 费米子 约化密度矩阵 最大特征值 偶数阶

## Citation

Zirun Nie. Yang's eigenvalue conjecture for even cuts with unrestricted degree ratios. Preprint, version 7.0, 31 December 2026. https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/v7.0

[Citation file](CITATION.cff) · [File checksums](SHA256SUMS)

```bibtex
@misc{Nie2026YangPairingFixedOrder,
  author = {Nie, Zirun},
  title = {{Yang's eigenvalue conjecture for even cuts with unrestricted degree ratios}},
  year = {2026},
  note = {Preprint, version 7.0},
  url = {https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/v7.0}
}
```
