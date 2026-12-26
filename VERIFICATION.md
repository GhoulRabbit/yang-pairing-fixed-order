# Verification of the sharp bounds

The [paper](paper.pdf) proves the threshold and stability results analytically. Its proof of Theorem 13.1 for fourteen particles uses the two exact polynomial certificates below. The remaining scripts illustrate the analytic argument or test it on small spaces. The Lean files certify 28 auxiliary statements.

## Reproduction

The first three commands require Python 3.11 or later and its standard library. The last also uses NumPy. Run them in the repository root with assertions enabled. The recorded environment was Python 3.12.14 and NumPy 2.3.5 on x86-64 Windows. The checks were repeated in a clean directory using only the scripts and the certificate data. No network access is required.

~~~sh
python -B -S verify_finite.py
python -B checks.py
python -B certificates.py
python -B identities.py
~~~

Expected outputs are [finite-checks.txt](finite-checks.txt), [checks.txt](checks.txt), [certificates.txt](certificates.txt) and [identities.txt](identities.txt). Each check exits with a nonzero status on failure.

## Polynomial certificates for fourteen particles

[verify_finite.py](verify_finite.py) is the checker for the proof in Section 13. It reads [finite-5.json](finite-5.json) and [finite-7.json](finite-7.json). To check one file, append its cut to the command above, for example

~~~sh
python -B -S verify_finite.py 5
~~~

For every even \(M\ge24\) write \(z=(M-24)/12\). At a maximizing pair for the specified cut, let \(F\) denote the squared exterior norm. The two lists of moments satisfy \(g_i\ge0,\ g_0=1,\ h_i=F g_i\). The following data express a positive polynomial combination of \(U g_i-V h_i\) as a sum of positive semidefinite tests. Since the constant weight of \(g_0\) is strictly positive, the identity implies \(F\le U/V\). The proof uses stationarity at this cut alone.

| Cut | Repeated and third degrees | Sectors | Positive definite matrices | Weights | Signed table orbits | Left degree |
| --- | --- | --- | --- | --- | --- | --- |
| 5 | 9, 5 | 119 | 238 | 36 | 100 | 5 |
| 7 | 7, 7 | 82 | 341 | 22 | 123 | 4 |

The checker verifies margins, powers, all matrix entries, positivity by integer Schur inequalities, and coefficient equality in every degree after transposition, signed exchanges and the vanishing contractions in the proof. It checks rejection after setting the final diagonal entry of each matrix to zero. Common-radix integer packing is used only for additions with a verified bound excluding carries. The identity is a polynomial identity with no upper limit on \(M\). No optimization software is needed for verification.

A separate local check used all nine entries of the exponent tables, a recurrence for permanents, a second elimination for positivity and exact evaluation at distinct integers. It checked 495 tables at eight points for cut five and 666 tables at six points for cut seven. These counts use the respective degree bounds seven and five for the two differences. The program distributed here checks the coefficients directly.

SHA-256 of the two data files

~~~text
8580adb6f69e635dae7e4a5d60c223a22cb0ac00e25d7a345f77a65537801d81  finite-5.json
6934828880bb1690efaa58d11a3dee203f300692c3b55c49c4334de6cedf0dc7  finite-7.json
~~~

All other cuts and the even dimensions through 22 are handled in the proof of Theorem 13.1. The examples attain the maximum. Classification and quantitative stability belong to the separate large-parameter theorem.

## Exact checks

[checks.py](checks.py) is the original finite test suite from [version 1.0](https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/v1.0). It uses signed determinants and Gaussian integers. It tests 87,380 basis transitions through eight orbitals, 960 paired examples covering all parity choices, two-body matrix entries in the support calculation and the projection of paired polynomials.

[certificates.py](certificates.py) uses rational arithmetic. It tests 24 transfer matrices with \(p=2,4,8,16,32,64\) and \(d=0,1,7,123456\). For each it constructs the inverse given by the transfer strings, checks the product against the identity and compares the first two rows coefficient by coefficient.

The 44 records in [certificates.json](certificates.json) use \(j=1,2,3,4,5,6,8,10,12,14,16\). For each \(j\), set \(c=10^6j^3\). The four ordered pairs \((A,B)\) are \((c,c),(c,12345c+7),(567c+3,c),(c+1,c+7)\). Each record contains rational weights for the **unscaled** rows of Proposition 4.1 in the order

\[
 Q_1^{(B)}(T),\ldots,Q_{2j-1}^{(B)}(T),\quad
 Q_1^{(A-j)}(U),\ldots,Q_{2j-1}^{(A-j)}(U),\quad U_{2j},
\]

where only odd indices occur in each list. The checker converts every row to \(T\) coordinates and verifies that their weighted sum is exactly \(T_0\). It checks positivity, the terminal weight \(1/Y(j,A,B)\), the two normalized first weights and the inequalities in the continuation region. It also checks the weighted column error and rejects a change of one in the last numerator of every record. To reconstruct the certificate file by exact elimination, run the following command in a separate copy.

~~~sh
python -B certificates.py --generate
~~~

The rational scalar checks verify the numerical majorants used in Sections 4–11. In particular they cover the two parts of the spectral bound, the loss in the critical power, the sum over singly occupied sites and the final two stability comparisons. Square roots are bounded by rounding upwards with integer arithmetic. The estimates reducing arbitrary dimensions to these constants, including the derivative bounds and the continuation argument, are in the paper. The 44 records illustrate this general argument.

## Complex exterior calculations

[identities.py](identities.py) enumerates 823,680 normal-ordering cases in seven orbitals and 688,128 even-form transitions in eight, nine and ten orbitals. The sign computations are exact. The remaining comparisons use complex floating-point arithmetic with a fixed seed. They test signed complementation, the two-copy rotation, the sphere-moment identities, mixed traces, repeated contractions and the odd anticommutator. Sphere moments are evaluated by grouping equal monomials and using their factorial integrals. The 332 odd anticommutator examples include the scalar terminal case.

All 1,756 matrix comparisons have residual below \(10^{-10}\) after division by the maximum of one and the largest modulus on either side. These calculations test the identities in small spaces, outside the large-size hypothesis of Theorem 1.1.

## Lean scope

All six original modules and the aggregate import were rebuilt with Lean 4.19.0 using the Mathlib revision in [lakefile.toml](lean/lakefile.toml). The [verification record](lean/verification.txt) lists the SHA-256 digest of each source and the axioms reported by the kernel for all 28 named statements. The rebuilt record is byte-for-byte identical to the original. The allowed axioms were propext, Quot.sound and Classical.choice.

The [module guide](lean/README.md) maps each file to the argument. The verified material includes the scalar identity behind Lemma 8.1, factorial ratios and counts, a rectangular complex Gram inequality, inequalities for transfer and exchange, and scalar implications for the earlier deficit argument. The new sphere-moment and transfer-system proofs, Proposition 6.1, the exterior representation, the new numerical thresholds, Theorems 1.1, 10.2, 11.2 and 13.1, and Corollary 12.1 have no end-to-end Lean verification. For a fresh rebuild run the following commands with Lean and Lake installed. Fetching Mathlib requires network access unless already cached.

~~~sh
cd lean
lake update
lake env python verify.py
~~~

## Typesetting

The source requires LuaLaTeX with Times New Roman and TeX Gyre Termes Math. Compile [paper.tex](paper.tex) twice, for example in a separate build directory created beforehand.

~~~sh
lualatex -interaction=nonstopmode -halt-on-error -output-directory=build paper.tex
lualatex -interaction=nonstopmode -halt-on-error -output-directory=build paper.tex
~~~
