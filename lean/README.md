# Lean verification for the paired-state argument

The six proof modules originally accompanied [version 1.0](https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/v1.0). The original verification record dates from version 2.0. This build checks the same 28 supporting statements for the [current paper](../paper.pdf), version 6.0. Section references below follow that version unless indicated otherwise.

- [Pair](Yang/Pair.lean) checks the exact squared identity in Lemma 8.1, the scalar bound and the implication for a conditional norm. The subset induction and common phases are proved in the paper.
- [Counts](Yang/Counts.lean) treats the factorial expression for the sharp constant, the ratios in Lemmas 8.2 and 8.3, the active-site count and the geometric decrement. Some indices are offset by one to avoid truncated subtraction on natural numbers.
- [Gram](Yang/Gram.lean) proves a complex rectangular cross Gram inequality used in Lemma 9.3. Its final form uses fourth powers. The application to exterior contraction matrices and the two-copy estimate are in the paper.
- [Transfer](Yang/Transfer.lean) gives real Hilbert space estimates for changes of test vector in the earlier Section 6. The same squared-loss argument appears in Lemma 9.1. The transfer matrices of the present Section 4 are a different calculation.
- [Exchange](Yang/Exchange.lean) checks absorption and weighted summation for occupation losses, used in the arguments of Lemma 8.3 and Proposition 10.1. The individual block bounds are proved in the text.
- [Gaps](Yang/Gaps.lean) proves scalar implications under the explicit hypotheses in that file, including the deficit absorption in Theorem 8.2 of version 1.0. Version 2.0 gives new uniform coefficients for both parities. Their derivations are in Sections 10 and 11.

The [verification guide](../VERIFICATION.md) distinguishes these checks from the new rational certificates, numerical tests and paper proofs.

## Lean 4.37.1

7 source files compiled with 0 warnings. The [record](verification-4.37.1.json) gives the source hashes, build order, warning counts and dependency revisions. The [toolchain](lean-toolchain) and [Lake configuration](lakefile.toml) fix Lean and [mathlib](https://github.com/leanprover-community/mathlib4/tree/58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf).

All 28 axiom sets agree with the Lean 4.19.0 record.

The direct build used the default warning policy. The logs were checked separately for warnings. The earlier scripts and verification records refer to Lean 4.19.0. The current run used direct compilation and separate axiom checks.

From this directory, with Elan, Git and Python 3.11 or later installed, run

```sh
lake update
lake exe cache get
python verify-4.37.1.py
```

The [rebuild script](verify-4.37.1.py) checks the pinned revisions and source hashes, compiles the files in a fresh directory and compares the axiom reports by name. Use `python verify-4.37.1.py --inputs-only` for a source and configuration check without compilation. For the original commands and evidence, check out the [Lean 4.19.0 snapshot](https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/1ab353b8d39fc35e27b6a8d73d2d4aae59e5e1ca).
