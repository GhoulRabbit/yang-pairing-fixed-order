# Verification of the sharp bounds

## Additions in version 6.0

Sections 25–36 are new. Sections 29, 30 and 33 use the exact checks described below. The other new results follow from the arguments in the paper. The existing Lean files cover 28 supporting statements from the earlier versions. No additional Lean claims are made for Sections 25–36.

### Uniform seventh cut and its consequence at the eighth cut

Run `python -B verify_uniform7.py` in this directory with assertions enabled. The check uses Python 3.11 or later and python-flint. The recorded run used Python 3.12.14 and python-flint 0.9.0. The supporting files are `verify_finite.py`, `verify_20.py`, `edge4.json`, `ledger.json`, `rawdual0.json.gz` and `rawdual2.json.gz`. The first two are the existing routines for the three-color coefficients. A complete run is in `uniform7-results.txt`. No numerical solver is involved.

The check starts from the three-color polynomial and both harmonic projection matrices. At four holes it solves the rectangular systems, checks the compatibility equations and verifies a positive separation with 102 matrix weights. For all even hole counts at least six it constructs the limiting linear tests at thirty integer nodes. Exact degree bounds and finite differences give polynomial identities, including a formula for the inverse of the changing system. After rescaling, the verifier proves rank 143 for all integer parameters and reconstructs two polynomial relations at each of 31 nodes. Positivity on the thirty full intervals follows from integer Bernstein coefficients with a rigorous rounding allowance. There are 132000 strict scalar or leading-minor checks in this last step.

The arithmetic establishes the finite linear algebra in the limiting moment lemma. The derivation of the tests, the compactness and rigidity arguments, the passage from a fixed number of holes to a uniform threshold, and the eighth-cut equality argument are analytic proofs in the paper. This is an exact certificate check in Python. It does not add a Lean formalization or compute a numerical threshold.

### The seventh cut at fixed particle number and large dimension

Run `python -B verify_reverse.py` in the directory containing the scripts, with Python assertions enabled. The recorded check used Python 3.12.14 and python-flint 0.9.0. It imports `reverse_channels.py`, `reverse_tests.py`, `verify_arc.py` and the pre-existing `verify_uniform7.py`, `verify_20.py` and `verify_finite.py`. It reads `reverse-map.json.gz` and `reverse-dual.json.gz`. The transcript is in `reverse-results.txt`. No optimization software is needed.

The first stage reconstructs three 540 by 540 matrices from the harmonic projections. It certifies the numerator and denominator formulas for their restrictions to 144 signed coordinates. It checks the polynomial kernel of the 110-variable system after removing a fully occupied orbital. The finite check solves 120 rational systems and verifies their ranks, zero identities and strict positivity for integer parameters from 10 through 49.

For larger parameters, the program constructs polynomial matrices of sizes 838 by 144 and 435 by 109. Integer arithmetic proves positivity of 113 and 121 Bernstein matrix coefficients in the two Gram tests. A floating-point Cholesky calculation proposes dyadic matrices for this step. Every residual is checked by exact integer diagonal dominance. A separate calculation proves positive margins on the weights and bounds the norms of their residuals on 38 and 15 intervals. The projection estimate in the paper turns the margins and norm bounds into exact positive identities.

These checks establish the linear algebra of the limiting moment lemma. The comparisons with other degrees, the passage to the limit, the occupied-orbital argument, the local rigidity theorem and the resulting existence of a common dimension threshold are proved in the text. The scripts give neither a numerical dimension threshold nor a Lean proof.

### Verification of local parity on blocks of size at most four

Run `python verify_parity.py` in the directory containing `blocks.json`.
The program needs only the Python standard library. The results shown
in `parity-results.txt` were obtained with integer and rational
arithmetic. No numerical optimizer is required for verification.

Each row of `blocks.json` specifies the four block counts, a common
denominator, three numerators with that sum, and nonnegative integer
multipliers in the order described in the paper. The verifier forms
the partial transpose polynomials in all three choices of output.
For a local product of a two-form and an orbital in dimension four
the two projection eigenvalues before and after transposition have
parameters (3,3). For two orbitals they have parameters (2,4) in
dimension four and (2,3) in dimension three. The count tests couple
the three outputs by the local one-body densities of a maximizing
triple. The proof of these constraints is in the paper.

The verifier checks the 24 rational dual rows. It also checks the
polynomial step inequalities for the two unbounded ranges and the
initial values needed to apply them. Among the 364 sorted triples
of mark counts from zero through eleven, it checks the grouping
criterion at each remaining three-dimensional count from zero
through seven and in the single range from eight on. Two exceptional
orientation sums are checked separately. This leaves 3,274 grouping
tests. A grouping is accepted only if it works simultaneously for
all assignments. A mark class is never split.

A separate local cross-check reconstructed the small exterior
multiplication operators on determinants, transposed them, and
checked their projection identities. It reproduced the 24 dual
values by tensor products of coefficient matrices. It also tested
each accepted grouping using the original unsorted assignments,
direct factorial ratios, and no reduction to the least ratio at a
fixed match count.

The proof uses the stated low-degree Yang bounds and the subset
convolution inequality. The script verifies finite arithmetic steps
in the proof. The tensor estimates and their application to exterior
products are proved in the text.

### Section 36

The proof of Theorem 36.1 is analytic. Optional independent checks of the conventions and scale choices are in [rotation](https://github.com/GhoulRabbit/yang-pairing-fixed-order/tree/v6.0/rotation). In that directory, run the following with Python 3.12, NumPy and SciPy. Keep assertions enabled. The exponent check requires only the standard library.

    python -B check_moment.py
    python -B check_sixth.py
    python -B check_fifth.py
    python -B check_quarter.py
    python -B check_beyond_powers.py

Each script has a matching text transcript. The first tests the normalization of the Majorana expansion and the two-copy rotations. The second checks the measurement identities, Gram derivatives and other exact matrix identities on small examples. The third includes 441 exact integer polynomial checks of the radial equation, together with finite-dimensional comparisons of tilted rotations and their Hessians. The fourth computes exterior powers by minors and checks the recursive matrix coefficient, the third cycle, signed angles and the tilted formula for two states. The last checks 45 scale inequalities at 84 rational endpoints. The numerical comparisons illustrate the identities on finite systems. The uniform estimates, compactness arguments, pressure propagation and exponent conclusion are proved in the paper.

The [paper](paper.pdf) proves the threshold and stability results analytically. Its proof of Theorem 13.1 for fourteen particles uses the two exact polynomial certificates below. The proof of Theorem 14.1 uses the separate comparisons for 24 orbitals. The proof of Theorem 15.1 uses two more polynomial identities for sixteen particles. Theorem 16.1 uses ten further identities in 26 orbitals. Theorem 17.1 uses three polynomial identities in the order nine, five, seven. Theorem 18.1 uses eleven further comparisons in 28 orbitals. The new certificates for Sections 19–24 verify single-variable and bivariate polynomial identities, matrix positivity and the equality conditions described below. The remaining scripts illustrate the analytic argument or test it on small spaces. The Lean files certify 28 auxiliary statements.

## Reproduction

The first eight commands in the following block require Python 3.11 or later and its standard library. The last in this block also uses NumPy. For Sections 19–24 use the additional commands listed below with python-flint 0.9.0. All modules needed by the checks are in the repository root. Run them in the repository root with assertions enabled. The recorded environment was Python 3.12.14 and NumPy 2.3.5 on x86-64 Windows. The checks were repeated in a clean directory using only the scripts and the certificate data. No network access is required.

~~~sh
python -B -S verify_finite.py
python -B -S verify_24.py
python -B -S verify_16.py 5 7
python -B -S verify_26.py
python -B -S verify_18.py
python -B -S verify_28.py
python -B checks.py
python -B certificates.py
python -B identities.py
~~~

Expected outputs are [finite-checks.txt](finite-checks.txt) for the first six programs, [checks.txt](checks.txt), [certificates.txt](certificates.txt) and [identities.txt](identities.txt). Each check exits with a nonzero status on failure.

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

## Three-color comparisons in 24 orbitals

Section 14 proves the formula for all cuts of every even particle number in 24 orbitals. Its first reduction uses the result through fourteen particles from Section 13, the cases of at most three particles in either odd slot, and the two-hole theorem. The checker [verify_24.py](verify_24.py) reads [orbitals24.json](orbitals24.json) and imports the elementary integer routines in [verify_finite.py](verify_finite.py). Run it with Python 3.11 or later, with assertions enabled and without third-party packages.

~~~sh
python -B -S verify_24.py
~~~

To verify a single split, add the two odd degrees, as in `python -B -S verify_24.py 5 15`. The full check requires the eight degree triples in the theorem in lexicographic order. It includes 1,149 Fischer tests, 212 comparison matrices, 106 positive weights and 96 signed relations. It rejects a zero last diagonal entry in each matrix of weights.

The comparisons use three stages in dimension 24. Dividing the conjectured value for the comparison triple by that for the maximizing triple gives a rational number \(\alpha/\beta\). Each matrix comparison uses either the current split, a case already proved in an earlier stage, or an initial case through fourteen particles, at most three particles in an odd slot, two holes or a zero degree. The checker reconstructs the two odd degrees for each positive comparison triple and verifies the stage order. The two variable-dimension certificates in Section 13 are independent of this argument.

### Layout of the 24-orbital data

Each record starts with the three degrees \(p,q,r\). Slot 0 means the polynomial on \((x,x,y)\), slot 1 the polynomial on \((x,x,z)\). All indices are zero based. In each matrix of weights, multiply the entries of the first list by the record's `common` and replace the specified zeros by the entries from the second list. Read the lower triangle row by row. The matrix of weights must be positive definite.

- `weights` stores the slot, moment index and weight. In each slot the first \(\lfloor p/2\rfloor+1\) moments are the self moments beginning at zero. The remaining indices give the mixed moments beginning at one. The checker reconstructs \(U,V\) in lowest terms and requires a strictly positive constant self weight in slot 0.
- `matching` stores the family index, moment index and signed integer multiplier. Families 0 through 3 are in the order displayed after the certificate identity in the paper.
- `sectors` stores the slot, shape \((c,u,v,h)\), divisor, row list and packed matrix. Each row gives occupancies \(A,C\) followed by the entries in that row of \(Q\). The degrees of the symmetric powers of the defining and cofactor representations are \(u,v\), respectively. The determinant exponent is \(h\).
- `comparisons` has the same format with shape \((i,d_0,\text{kind},c)\) and each row indexed by the number \(k\) selected from the second input. The two kinds `prod` and `cont` use exterior multiplication and contraction, respectively. Here \(d_0\) is the degree of the first output color.

The checker expands the Fischer polynomials at a product of two unitriangular matrices, recovers the coefficients by successive subtraction and multiplies by the table factorials. Each comparison is expanded independently from the degree marker. The substitutions for Hodge complements are applied before taking signed orbits. The remaining coefficients in every slot must vanish separately. The two matrix representations and the three stages are proved in the text.

A separate local calculation compared the product, contraction and ordinary Gram formulas to exterior algebra on sparse complex inputs in dimensions seven through nine. All 2,880 scalar comparisons agreed. This check and the certificates for Section 14 have no Lean formalization.


## Polynomial certificates for sixteen particles

[verify_16.py](verify_16.py) checks [particles16-5.json](particles16-5.json) and [particles16-7.json](particles16-7.json). Its table format is that of Section 13 with column variable \(z\). In either record the two odd degrees give a fixed cut, with no comparison to any other cut. The proof for sixteen particles in 24 orbitals is already included in Section 14.

| Cut | Degrees | First dimension | Reference dimension | Sectors | Positive definite matrices | Weights | Signed table orbits | Left degree |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 5 | 11, 5 | 26 | 28 | 151 | 302 | 50 | 128 | 6 |
| 7 | 7, 9 | 24 | 24 | 120 | 240 | 30 | 137 | 5 |

The dimension is the first dimension plus \(12z\). In a complemented color the first symmetric power is shifted by the difference between the actual and reference dimensions. At cut five this gives the factor \(\prod_{i=0}^{\ell-1}(T_{cc}+12z-2-i)\) for the diagonal \(T_{cc}\) of the reference table, with \(0\le\ell\le3\). At dimension 26 a negative total diagonal gives zero coefficient after Hodge complementation. Section 15 proves this endpoint rule. At cut seven the corresponding factor uses \(12z\) in place of \(12z-2\) and \(\ell\le2\).

The checker expands all powers and checks the coefficient identities, row margins, nonnegativity of shifted powers, positivity of every matrix, a negative control for each matrix, all positive weights and the presence of a positive constant term on the zeroth self moment. No floating-point solver is needed.

A second calculation constructed the full three-by-three exponent tables and verified the identities by interpolation. At cut five it checked 637 tables at ten distinct points, with residual degree at most nine. At cut seven it checked 734 tables at eight points, with residual degree at most seven. The coefficient checker supplied here suffices on its own.

SHA-256 of the two data files

~~~text
f96ebc567200b14d014dffbd383cee196460100b9d3fc3acf183abba375240ac  particles16-5.json
b30217b6ba3417f36e55a22a5c007e08b035f3e3e3b8f24f9aa6c2cfceac86cd  particles16-7.json
~~~

## Comparisons in 26 orbitals

[verify_26.py](verify_26.py) checks [orbitals26.json](orbitals26.json) using the integer routines of [verify_finite.py](verify_finite.py). It uses the data format of the 24-orbital certificates. The ordered triple now specifies the repeated degree followed by the two possible third degrees. The repeated degree can be even. A row or column exchange of the two repeated colors has sign \((-1)^p\), and the checker retains all full contractions in the five records with even repeated degree.

~~~sh
python -B -S verify_26.py
~~~

The full check covers ten triples in six stages, with 1,072 Fischer tests, 349 comparisons, 147 positive weights and 182 signed relations. It checks the order of every comparison, rejects a zero last diagonal entry in each matrix of weights and tests the coefficient identity separately in each occupied slot. To inspect the comparison for the five-particle cut of eighteen particles, use `python -B -S verify_26.py 5 13`. For the nine-particle cut of twenty particles use `python -B -S verify_26.py 6 9`, since that record repeats the six-hole form.

The initial cases include all triples of positive even degrees. The two smallest entries then sum to at most sixteen, so the consecutive-degree bound reduces the claim to the previously proved odd cuts in that range. For other triples the checker sorts the two odd degrees and uses this pair to determine the stage.

The SHA-256 digest of `orbitals26.json` is `b720fd8241eff7b1e8f358d53aadfef0d1f549df977e6e9991507e7210a76aab`.

## Polynomial certificates for eighteen particles

[verify_18.py](verify_18.py) reads [particles18-9.json](particles18-9.json), [particles18-5.json](particles18-5.json) and [particles18-7.json](particles18-7.json). For all three identities the dimension is \(M=28+12z\), where \(6z\) is a nonnegative integer. The complementary margins refer to 30 orbitals, so the varying exponent in the first symmetric power receives an increment of \(12z-2\). The column variable is \(z\).

| Cut | Repeated degree | Other degree | Fischer sectors | Comparisons | Positive definite blocks | Weights | Table orbits | Degree on left |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 9 | 9 | 9 | 133 | 0 | 553 | 13 | 262 | 4 |
| 5 | 5 | 13 | 91 | 4 | 184 | 28 | 51 | 5 |
| 7 | 7 | 11 | 115 | 4 | 579 | 30 | 143 | 5 |

The checker uses the integer expansion of Sections 13 and 15, including the negative control on each positive definite block. At cut nine it constructs the alternating sums of row and column permutations for every table. Exchanging the repeated colors and transposing the table reduce these equations to 78 independent relations on 262 real orbits. Integer elimination checks that each coefficient of the difference of the two sides lies in the span of these relations. The averaging argument in Section 17 supplies the relations for a maximizing pair. No comparison with a different cut is needed there.

The files for cuts five and seven include a scalar comparison and three matrix comparisons. The scalar leaves one particle out of two copies of the repeated form. It uses the bound for cut nine at cut five, then the bound for cut five at cut seven. The matrices use the Hodge complement of the other form and leave one, three or five particles in the first color. They compare with the same split or one with at most sixteen particles. The checker expands the varying binomial coefficient by falling products. For each orbit and each power of \(z\) the difference is exactly zero.

A Fischer sector has factor `multiply` divided by `divide`. A comparison has divisor `divide` and numerator one, except for the matrix comparisons with three or five particles left in the first color. There the numerator is \((d_0+s)!\) in the notation of Section 17. Row labels for a matrix comparison select the exponents in the two-color projection, starting at zero. For the one-particle comparison only the first diagonal entry is used. The format of the polynomial columns and integer matrices agrees with Section 13.

To test an individual identity, append its cut to the command, for example `python -B -S verify_18.py 7`. The deductions in the paper use all three identities in the displayed order. Sections 14 and 16 and Kuprel's result supply the smaller dimensions.

SHA-256 digests follow in the order of application.

~~~
6dda28f1d6da506e5764f71ca196d82620c733ccf43998fbd6a019cd608d70f2  particles18-9.json
d3a882ddd0c0b8d951bc6d52088a084012153f55b9dbb00ed682c62aa7a8f663  particles18-5.json
900ee9613ae791d6595dc75c31e1e4cd8b340fca1370d12a2e865696f1e8eb54  particles18-7.json
~~~

## Comparisons in 28 orbitals

[verify_28.py](verify_28.py) checks [orbitals28.json](orbitals28.json) with the integer routines in [verify_finite.py](verify_finite.py). The data format and unitriangular expansion are those of the 24-orbital certificates. All eleven triples require two slots. The repeated degree is even in eight triples, so those retain every full contraction. The check covers 1,365 Fischer tests, 473 comparisons, 190 positive weights and 274 signed relations.

The program sorts the two odd degrees of each comparison target and checks the order of application in seven stages. The starting cases include odd degrees summing to at most eighteen. For all-even triples the two smallest degrees sum to at most eighteen, and the consecutive-degree bound applies. To check the nine-particle reduction of twenty fermions separately, use `python -B -S verify_28.py 8 9`. This record repeats the eight-hole form.

The SHA-256 digest of `orbitals28.json` is `79843f521f23e79bd76ffbec863e464810e47f937a375acb2193e9fc81ac0721`.

## The fifth and sixth cuts at twenty particles

Run these commands in the same directory as [verify_finite.py](verify_finite.py). Python 3.11 or later with assertions enabled suffices. The expected output is in [checks20.txt](checks20.txt).

~~~sh
python -B -S verify_20.py
python -B -S verify_20_four.py
~~~

[verify_20.py](verify_20.py) reads [particles20-5.json](particles20-5.json). It proves the two separating inequalities for all even hole numbers r at least ten. The argument uses the variable (r − 10)/20. The two entries give the occupation inequality and the joint estimate for the squared norms, in that order. Each lists the repeated or first degree, the other degree, the first hole number, the positive denominator, the nonnegative multipliers and the channel functionals. A functional is an array of integer rows in ascending powers of the variable. The columns are the lexicographically smaller members of transpose pairs of exponent tables, counting a symmetric table once.

The program checks the signed coefficient identities and decomposes the functional tests by highest weight. It reconstructs the harmonic projection on the three-color weight space and checks every nonzero coefficient matrix by exact positive pivots. The occupation estimate uses 51 identities and 649 positive matrices in 108 sectors. The joint estimate uses 130 identities and 950 positive matrices in 120 sectors.

[verify_20_four.py](verify_20_four.py) reads [particles20-4.json](particles20-4.json). It proves the comparison on the orthogonal complement. Here the variable is (r − 10)/12. The sector and column conventions are those of the fourteen-particle certificates, with reference dimension 29 and unsigned swaps of the first two colors. The comparison multiplier has three positive coefficients and uses the previously proved fifth cut at sixteen particles. The checker verifies 38 identities, 21 positive moment weights and 210 positive definite blocks in 59 sectors. It also tests rejection of a nonpositive modification of each block.

All calculations in these two programs use integers. An independent local check used the trace recurrence for harmonic columns, rational Gram inverses, permanent recursion and exact interpolation. It recovered the same 1,599 positive coefficient matrices. A separate calculation for the four-form estimate retained all nine exponents, evaluated the identities at seven integers and verified each block by exact rational Schur elimination. The paper supplies the exterior-algebra identities, the representation argument and the deduction from the three inequalities. The Lean coverage remains unchanged.

## Reduction of the fifth cut to the fourth in one fewer dimension

Run the following command with Python 3.11 or later, assertions enabled, and python-flint installed. The exact calculation was tested with python-flint 0.9.0. The script imports [verify_20.py](verify_20.py) and [verify_finite.py](verify_finite.py) from the same folder. It reads [reduction.json](reduction.json) and needs no numerical solver.

~~~sh
python -B verify_reduction.py
~~~

The expected output is [checks5.txt](checks5.txt). In all 24 regions the checker enforces the prescribed degrees, chart and initial point. Nine regions prove the occupation bound. The other fifteen prove the estimate for the remainder. Each packet contains the following data.

* `p,q,r,chart` select the first degree and parameter map. The last two degrees at the initial point are 5 and `q`. The ambient dimension there is `p+q+r`.
* `forms` contains one functional per channel. Use the channel order −1, 2, 0 for p = 5 and −1, 2, 1, 0 for p = 4. Divide every entry by `denominator`. Columns correspond to the lexicographically smaller members of transpose pairs of tables at degrees (p, 5, 15). The paper specifies the nine polynomial rows in charts 4 and 5 and the monomial rows on rays 6 and 7.
* Divide `tau` and `weights` by `scale`. For p = 4 the single multiplier is α. For p = 5 charts 4 and 5 list α₀ through α₂ followed by β₀ through β₆. The rays give α₀ through α₆ and use zero β.
* `mx` specifies the exponents in the positive diagonal column scalings for charts 4 and 5. The keys are the channel and reference highest-weight parameters (c,u,v,h). The integer degrees start at q = 15 and r = 14 for this reference calculation, regardless of where the certificate region begins.

The script checks all 51 or 130 coefficient identities using rational arithmetic. It then builds the projected matrix entries, imposes the exterior symmetry and contraction relations specified in the paper, and expands each entry using exact bivariate polynomial arithmetic. The program deletes zero rows together with the corresponding columns in each coefficient matrix and checks that the rest is positive definite by exact integer pivots. It verifies 52,036 nonzero coefficient matrices in all.

The representations, the restrictions at a vanishing contraction and the passage from the inequalities to the reduction of the fifth cut are proved in the paper. The reduction leaves the sharp value on the odd-dimensional fourth cut as a separate question. The Lean coverage is unchanged.

## The fourth cut in odd dimension and the fifth and sixth cuts

In the same directory as the other checkers, run

```text
python verify_cones.py
```

Use Python 3.11 or later with assertions enabled and `python-flint` (tested with 0.9.0). The checker imports `verify_finite.py`, `verify_20.py` and `verify_reduction.py`. Those files also have their own checks for earlier parts of the argument. Run them separately as described above.

The input `four-cones.json` contains integer coefficients for two regions in the plane of degrees and ten boundary rays. Its SHA-256 digest is `1285d253215a8a4f391df0fbb7c97084692ffa700c96b4418c5e0e27060a30a0`. The output is recorded in `check-cones.txt`.

For each region or ray, the checker forms the moment identity on all 38 coefficient orbits and verifies positivity of the nine scalar polynomials after shifting the origin. In each required harmonic sector it constructs a matrix polynomial from the projected divided columns. It checks any stated null vector before removing one coordinate. In the two regions the changes of columns include separate rescalings for the coefficients of each power of the second parameter. Exact integer elimination checks the resulting coefficient matrices after removing zero rows and the corresponding columns. There are 456 orbit identities, 456 polynomial null vectors, 468 nonzero scalar coefficients and 7,978 nonzero coefficient matrices across all twelve charts.

A second local implementation checked the same data independently using symmetric-power permanents, Gram projection, finite differences with degree bounds and leading principal minors. The public checker uses direct polynomial arithmetic. Neither run uses a numerical optimization result as a premise. The exterior-algebra identities, the reduction to the sector tests, the induction and the transfer to degree six are proved in the paper. These steps and the new certificate checks lie outside the Lean development.

## Equality at degrees four and five

Run `python verify_equality.py` after `python verify_cones.py`, with the same dependencies. The output is recorded in `check-equality.txt`. This check uses the same `four-cones.json` and requires the positivity checks of the preceding program.

The one-body trace functional vanishes in 23 of 25 harmonic sectors in the first complemented channel. The checker verifies this polynomial identity on each chart. It checks a common polynomial null vector with positive first coordinate in one of the two remaining sectors. It also checks the 24 constant matrices of order four from the bound in these sectors, after the indicated deletion in the first sector, by exact positive pivots. The strict positivity argument on the full charts and the identification of maximizers are in the paper.

## Equality at the fourth cut in all odd dimensions

Run `python verify_odd4.py` after the preceding two checks, with the same dependencies. This program reads `eq-rays.json` and the first null-vector list from `four-cones.json`. It verifies the eight additional polynomial identities in the original formal coordinates. It constructs the harmonic sectors at each actual fixed odd degree, checks the signs of the two comparison weights and verifies 1,397 nonzero coefficient matrices after the stated restrictions. It repeats the two-sector trace check, including strict positivity at the origin. The recorded output is in `check-odd4.txt`. A separate local reconstruction by permanents and Gram inverses reproduced the 1,397 coefficient tests.

## Equality at the fifth cut

Run `python verify_fifth_equality.py` with assertions enabled, Python 3.11 or later and python-flint (tested with 0.9.0). Keep `fifth-equality.json`, `verify_finite.py`, `verify_20.py` and `verify_reduction.py` in the same directory. The expected output is in `check-fifth-equality.txt`.

The first array holds fourteen points and four rays. For each parameter set the two identities have opposite signs on the difference between the fourth mixed moment and its paired value. The program checks all 36 identities in the signed real coefficient coordinates. It tests the 2,036 nonzero harmonic matrices by Newton's identities, verifying nonnegativity of the 3,104 nonzero coefficients of positive degree in the determinant variable. On a ray the signs are exact polynomial tests in the number of holes minus six. The second array adds the two chart-7 tests at the initial point (13,12), with 1,599 further positive coefficient matrices.

A separate local calculation reconstructed the color action by a permanent recurrence, projected by rational Gram inversion in the trace kernel, and summed principal minors after exact interpolation with degree bounds. It obtained the same counts. The argument identifying the two comparisons and deducing the equality cases is given in the paper. The verification uses integer and polynomial arithmetic. The Lean files cover the supporting statements specified above.

## Seventh cut at twenty particles

Run `python -B verify_seventh_13.py` with assertions enabled in the same directory as the other certificate files. Python 3.12 and python-flint 0.9.0 were used. The script reads `seventh-13.json` and uses functions from `verify_finite.py`, `verify_20.py`, `verify_reduction.py` and `verify_fifth_equality.py`. The recorded output is `seventh-13-check.txt`.

Each entry contains an anchor and a packet of integer arrays. The first fifteen anchors cover even values of r between 10 and 38. The final packet is a polynomial identity on r at least 40. Each array is in ascending powers of r. The key 8 gives the 25 multipliers in the proof. The other three keys give the color functionals in the fifth-cut format. The script verifies the two-color exchange rows by exact inversion and multiplies back by the defining matrix. It checks the multiplier signs, the identities on all retained signed orbits, and all coefficients of the determinants of the harmonic tests. The total is 16 identities, 1968 nonzero matrices and 3824 nonzero coefficients of positive determinant degree.

For a separate local check, a second implementation constructed the matrix tests by permanent recursions, inverted the harmonic Gram matrices over the rationals, and checked sums of principal minors. It also recovered the two-color functionals from triangular binomial matrices. The counts agreed. The proofs of the comparison inequalities, the transfer restrictions, and the passage from the certificates to the theorem are given in the paper. This portion has no Lean formalization.

## Ninth cut at twenty particles

Run `python -B verify_ninth_11.py` with assertions enabled. The file `ninth-11-check.txt` records the output. The checker reads `ninth-11.json` and uses the preceding modules `verify_finite.py`, `verify_20.py`, `verify_reduction.py` and `verify_fifth_equality.py`. Python 3.12 and python-flint 0.9.0 were used.

The same 15 points and polynomial ray as at the seventh cut cover all remaining even r. The key 8 gives sixteen multipliers. The key 0 gives a functional on transpose representatives. Each list runs in ascending powers of r. The checker verifies the identities on all remaining signed orbits, checks all multiplier signs, and computes the coefficients of each determinant by Newton's identities. There are 16 identities, 1152 nonzero matrices, and 3792 nonzero coefficients of positive determinant degree. All computations use integers. The last packet uses polynomials of degree at most four with coefficients of up to 2030 decimal digits and takes several minutes to check.

A second local implementation used permanent recursions and rational inverses of the harmonic Gram matrices. It recovered the polynomial matrices by exact interpolation and verified sums of principal minors. All counts agreed.

The comparison with two third-cut bounds, the transfer equation, and the implication for the conjecture are proved in the paper. No Lean verification is claimed for these steps.

## The third cut with three odd degrees

Run `python verify_third_odd.py` with assertions enabled, using the Python and python-flint versions above. Its inputs are `third-odd.json`, `verify_finite.py`, `verify_20.py` and `verify_reduction.py`. The expected output is in `third-odd-check.txt`. The four regions for each of the two inequalities give eight polynomial identities and 3,559 positive coefficient matrices. All harmonic columns are tested. A separate local check using permanents, rational Gram projection, finite differences and determinants gave the same counts. The proof of the inequalities from these tests, the residual estimate, the covariance bound and the equality argument are mathematical arguments in the text. They are outside the Lean verification.

## Independent sign checks in Sections 19–24

Run `python -B -S color_check.py` and compare the output with [color_check.txt](color_check.txt). This separate calculation uses only the Python standard library. Starting from sparse complex exterior forms it expands the occupied minors in orbital order. It compares the relevant coefficients with direct products, contractions, the covariance and cyclic traces. The degree pairs include (7,13) and (9,11). The tests are small checks of conventions. The paper proves the identities for general inputs.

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

The [module guide](lean/README.md) maps each file to the argument. The verified material includes the scalar identity behind Lemma 8.1, factorial ratios and counts, a rectangular complex Gram inequality, inequalities for transfer and exchange, and scalar implications for the earlier deficit argument. The new sphere-moment and transfer-system proofs, Proposition 6.1, the exterior representation, the new numerical thresholds, Theorems 1.1, 10.2, 11.2, 13.1, 14.1, 15.1, 16.1, 17.1 and 18.1, Corollary 12.1 and all results of Sections 19–36 have no end-to-end Lean verification. For a fresh rebuild run the following commands with Lean and Lake installed. Fetching Mathlib requires network access unless already cached.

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
