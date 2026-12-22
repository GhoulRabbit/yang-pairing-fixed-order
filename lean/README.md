# Formal verification for fermionic reduced density matrices

Use Lean 4.19.0 and Mathlib at the commit in [lakefile.toml](lakefile.toml). In this directory run

```sh
lake update
lake env python verify.py
```

With an existing matching Mathlib build, the same test can be run using `--lean` and `LEAN_PATH`. The script compiles each source in a fresh directory, audits all 28 named propositions with `#print axioms`, and writes the [verification record](verification.txt). The aggregate file [Yang.lean](Yang.lean) imports all six proof modules.

- [Pair](Yang/Pair.lean) verifies the three-square identity in Lemma 2.1, the resulting scalar bound and the implication for a conditional norm. Its lowercase and uppercase variables stand for the conditional root mean squares given absence and presence. Induction and phase compatibility are in the text.
- [Counts](Yang/Counts.lean) defines the factorial expression for Y, proves the two exact ratios used in Section 5, bounds the decrement, and checks the active-site count including a possible last unpaired orbital. The natural-number arguments in the ratios are offset by one to avoid truncated subtraction.
- [Gram](Yang/Gram.lean) proves the rectangular complex cross Gram bound in Lemma 7.1. The quantity hs2 is the squared Hilbert–Schmidt norm. The final inequality takes fourth powers to avoid square roots. Applying it to contractions and invoking Visconti's theorem are steps in the paper.
- [Transfer](Yang/Transfer.lean) gives the real Hilbert space inequalities for the two changes of test vector in Section 6. In transfer the map is scaled so its squared norm is at most 1 + η. Apply it to multiplication or contraction on the underlying real spaces.
- [Exchange](Yang/Exchange.lean) checks the absorption and weighted summation of the occupation losses in Lemma 5.2 and Proposition 8.1. The argument f in exchange represents the square of the quantity fᵢ in the paper. The inputs include the individual conditional loss bound and the site estimate.
- [Gaps](Yang/Gaps.lean) checks the final scalar inequalities, including the coefficient of r² in Theorem 8.2, and the implication from positive loss to vanishing errors. In odd_gap the squared norms are divided by the leading value C. Its hypotheses are explicit small-error conditions implied by the limiting argument in Proposition 4.3.

These statements cover parts of the proof. The exterior algebra representation, de Finetti input, Hilbert–Schmidt input, limiting arguments, and classification of extremizers remain in the [mathematical text](../paper.pdf). The separate [finite checks](../checks.py) test the determinant signs and normalizations in small dimensions.
