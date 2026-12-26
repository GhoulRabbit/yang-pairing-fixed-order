# Lean verification for the paired-state argument

The six modules were written for [version 1.0](https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/v1.0). The mathematical sources and the pinned toolchain are unchanged through version 3.0. The verification record dates from version 2.0. The [fresh verification record](verification.txt) lists the 28 statements and their axioms. Section references below refer to the [current paper](../paper.pdf).

Use Lean 4.19.0 and Mathlib at the revision in [lakefile.toml](lakefile.toml). In this directory run

~~~sh
lake update
lake env python verify.py
~~~

With a matching Mathlib build, the same test can be run with the Lean executable specified by the option --lean and dependency directories listed in LEAN_PATH. The script compiles in fresh temporary directories with warnings treated as errors and audits the axioms of the named propositions. The aggregate [Yang.lean](Yang.lean) imports all six proof modules.

- [Pair](Yang/Pair.lean) checks the exact squared identity in Lemma 8.1, the scalar bound and the implication for a conditional norm. The subset induction and common phases are proved in the paper.
- [Counts](Yang/Counts.lean) treats the factorial expression for the sharp constant, the ratios in Lemmas 8.2 and 8.3, the active-site count and the geometric decrement. Some indices are offset by one to avoid truncated subtraction on natural numbers.
- [Gram](Yang/Gram.lean) proves a complex rectangular cross Gram inequality used in Lemma 9.3. Its final form uses fourth powers. The application to exterior contraction matrices and the two-copy estimate are in the paper.
- [Transfer](Yang/Transfer.lean) gives real Hilbert space estimates for changes of test vector in the earlier Section 6. The same squared-loss argument appears in Lemma 9.1. The transfer matrices of the present Section 4 are a different calculation.
- [Exchange](Yang/Exchange.lean) checks absorption and weighted summation for occupation losses, used in the arguments of Lemma 8.3 and Proposition 10.1. The individual block bounds are proved in the text.
- [Gaps](Yang/Gaps.lean) proves scalar implications under the explicit hypotheses in that file, including the deficit absorption in Theorem 8.2 of version 1.0. Version 2.0 gives new uniform coefficients for both parities. Their derivations are in Sections 10 and 11.

The [verification guide](../VERIFICATION.md) distinguishes these checks from the new rational certificates, numerical tests and paper proofs.
