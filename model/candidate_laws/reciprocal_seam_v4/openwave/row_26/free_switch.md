# One unprobed sweep, two local exchange derivatives and a sharp degree test

**A single terminal colour word at each end measures a cubic of the free exchange generator.** Its mean gives the full class entropy slope on the stationary singlet experiment. Even all ordered products of up to two generator insertions in the sweep can miss that slope. No choice of logarithm branch turns the sweep itself into an energy proportional to either class slope or any nonzero combination of the two on this domain.

[Exact controls](free_switch.json) · [Construction](free_switch.py) · [Independent checks](test_free_switch.py) · [Earlier measured-branch comparison](tagged_action.md)

## 2a · What G and B can measure

Use the [named nine holders](nested_screen.md), release 20261203-electric-seams-v1, Level 202 radius 3000, seed 2026120202, manifest SHA-256 4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47. This is a simulated follow-up using prepared singlets, three equal-charge colours, fixed exterior and a repeating calendar. Count continuing records including waits from before DG. The contacts are DG, GH, GI with BC, CD with BF, DE with AB. There is no phase tag, intermediate measurement or clock change in the release.

On fresh copies the members of GHI and BFA read their names in a common basis at the fifth mark. Let E be the mean number of equal pairs within the triple and T the all-equal frequency. Include every outcome. The [word identities](price_noise.md) give the sum C of the three odd means and the switch probability w on a separate price experiment,
\[
 C=3-2E,\qquad w=E-5T .
\]
Throughout, the target register is the [two-class register](class_screen.md), grouping colours 0 and 1. At the uniform triple blank its logical entropy slope is
\[
 dS=a\,dC-k\,dw,\qquad a=\ln2/3+\ln3/10,\quad k=3\ln3/10 .
\]
Thus absolute errors \(\epsilon\) per difference in E and T cost at most \((2a+6k)\epsilon\) in this linear comparison. This is a first variation at the blank, even though the word identities are exact for finite changes.

## Which free action is measured?

Take the two internal visits GH and GI, or BF and BA. Let P and Q project on the odd sign of their respective swaps. In units of odd phase the gate is \(T_P=e^{-i\pi P/2}\). The common extra phase t on the two exposures gives the derivative at the **unmodified** point
\[
 U(t)=e^{-i(\pi/2+t)Q}e^{-i(\pi/2+t)P},\quad
 A=iU(0)^\dagger U'(0)=P+T_P^\dagger QT_P.
\]
The full sweep derivative is its pullback through earlier turns. Disjoint turns cancel. A common *fractional* exposure derivative multiplies A by \(\pi/2\). Hold the common electric term fixed or subtract it. No conversion to a proper second has been made.

A is conjugate to \(P+Q\). Its eigenvalues on symmetric, mixed and alternating sectors are respectively 0, the pair \(1/2,3/2\), and 2. In the mixed two-dimensional multiplicity space the two odd rays have squared overlap \(1/4\). With \(\widehat C\) the sum of all three odd projectors and \(W=(P-Q)^2\), the following hold on the full triple.
\[
 W=2A-A^2,\qquad
 \widehat C=2A^3-6A^2+11A/2 .
\]
Both are central on the triple, so they pass through the two turns to the terminal word. The common-basis score has these means for every common-rotation invariant input. The spectral function \(a\widehat C-kW\) of A takes the nonnegative values \(0,3a/2-3k/4,3a/2-3k/4,3a\) in increasing eigenvalue order. It merges the two middle levels. It is the class score up to an additive constant. A terminal word estimates its mean without needing a sharp measurement of A.

There is also a direct sensitivity interpretation. Use opposite shifts \(t,-t\) in the two gates to define \(U_-(t)\). Then
\[
 [U_-(t)-U(0)]^\dagger [U_-(t)-U(0)]=2(1-\cos t)W .
\]
Factor off the unperturbed end turns and expand the two projectors. The [test](test_free_switch.py) checks this against finite shifts. These shifts are calculation controls. The experiment infers the coefficient from unaltered visits. A detector of interference between two differently timed histories would be additional apparatus.

## Why degrees one and two can fail

Let F be the sweep and \(\Theta\) the [singlet antiunitary](singlet_modes.md#the-six-holder-construction) from the alternating form on nine paired colour symbols. It negates every swap and sends an arbitrary partial exchange \(e^{-itP}\) to \(e^{it}e^{-itP}\). For any sequence of these exchanges, the traceless part of **every** first derivative \(iU^\dagger\partial U\) is odd under \(\Theta\). This covers arbitrary smooth changes of durations or of strain implemented only by changing those exposures, including products over many sweeps. The [cosine drives](matched_sources.md) are even. Consequently the mean derivative misses them at every exposure, although both entropy slopes can be varied independently. This also excludes a first derivative made stationary by sweep averaging.

For the sharper test grant every mean and every complex ordered product of two active generators within **one** sweep starting before DG, evaluated at native exposures. Write \(X_j\) for the jth active swap pulled back through earlier turns. This includes ordinary phase derivatives up to second order of the relative sweep operator, as they use factors \((I-X_j)/2\). On the odd steady tangents
\[
 B_n=(F^n-F^{-n})/(84i),\quad n=1,\ldots,21 ,
\]
all anticommutator changes for \(X_j,X_k\) vanish by symmetry. Only the swap means and \(i[X_j,X_k]\) remain. There are six independent swap means. At either end the two active means agree because the outer odd mean changes by half the first active odd rate minus half the second and must repeat. This follows from [the two-turn identity](test_tagged_action.py). Only eleven commutators are nonzero.

The [exact calculation](free_switch.py) contracts these seventeen rows with \(B_n\). For any Hermitian row H this uses \(\mathrm{Im}\,\mathrm{tr}(F^n H)/42\). Clear powers of two from rows and columns. Adding both triple swap sums gives rank **19** already on the first nineteen columns. Invert that square table for the two final unit vectors and normalize each drive's absolute coefficient sum to one. The [receipt](free_switch.json) gives all coefficients. Add each tangent with either sign and magnitude \(1/16\) to the [faithful blank](nested_screen.md). Positivity follows from the blank lower bound and the unit norm bound for each unscaled sine.

| Perturbed end | High minus low in E there | Other end | Both w changes | Every first and second moment change |
|---|---:|---:|---:|---:|
| GHI | +.000041724 | 0 | 0 | 0 |
| BFA | +.000066845 | 0 | 0 | 0 |

Absolute errors below .000020 per arm in E resolve both changes. The test independently propagates the 42 singlet columns and checks all 64 ordered products and terminal word means. The equalities of input moments also defeat nonlinear postprocessing of those same numbers. Together with the cosine test this makes the cubic sharp. Among functions of the local A, the class score is unique up to a constant for the specified slope on all steady tangents. Indeed the means of A, W and \(\widehat C\) vary independently by the same ranks and the nonzero switch on an even drive.

**Longer records.** Adding just four commutators of DG with next sweep's DG, GH, GI and BC gives rank **21** on the sine directions. These span the odd stationary part because F has 42 simple eigenphases in conjugate pairs. Together with W from second moments this recovers the two slopes algebraically. The rank calculation grants ordered responses. It does not supply a minimally disturbing instrument to read them.

## Could a logarithm of the whole sweep be that energy?

Suppose one Hermitian generator on the singlet reproduces F in a common elapsed interval, allowing an overall phase, arbitrary scale and arbitrary integer branch for each mode. Its mean slope cannot equal a nonzero fixed real combination of the two class slopes on all steady inputs. The argument applies also if only the even stationary tangents are tested.

**Reason.** F is fixed by \(\Theta\), with \(\Theta^2=-I\). The simple spectrum excludes real eigenvalues since their eigenspaces would contain orthogonal partners. A generator as above is diagonal in the sweep basis. On each conjugate pair its eigenvalue sum belongs to one common affine lattice, since opposite phases cancel modulo \(2\pi\). On the even tangents only these sums contribute. For either end the three swap means have zero change there. Thus the centred eigenvalue columns of the two [conserved switches](singlet_modes.md), denoted \(b_G,b_B\), would have a nonzero real combination proportional to a rational column. Each column repeats on conjugate pairs. They are independent by the matched drives.

**Exact exclusion.** The [test](test_free_switch.py) works with four times each centred switch. Use \(U=16F\). The conserved projection of \(4W\) is a polynomial of degree at most 41 in U, with coefficients determined by preserving the traces against powers 0 through 41. The Gram matrix \(\mathrm{tr}(U^{i+j})\) is invertible modulo 109 with \(i_{\rm imaginary}\mapsto33\), proving simple spectrum both in characteristic zero and after reduction. The trace system and centring by 42 introduce no bad denominators. The four reduced matrices consisting of the two centred projections and their 109th powers have rank **four** when flattened as columns. In a simultaneous eigenbasis over the splitting field the four columns
\[
 b_G,\ b_B,\ b_G^{109},\ b_B^{109}
\]
are therefore independent, with powers entrywise.

To see why this excludes even arbitrary real coefficients, clear the hypothetical rational column to a primitive integer column n. All three-column minors of \([b_G,b_B,n]\) vanish. These are identities of algebraic numbers. Reduce them above the chosen prime, keeping the order of all eigenvalues. This is legitimate because the eigenvalues of U satisfy a monic integer polynomial over the Gaussian integers. Adjoin them to the coefficient ring localized at the prime and take a maximal ideal above it by integrality. Their reductions are distinct by the invertible Gram matrix. Now n remains nonzero and must lie in the reduced two-column span. Raising the relation to the 109th power fixes n and puts it in the disjoint span of the two powers, a contradiction.

## 2b · Limit of the inference

The untagged action gives a fluctuation comparison on this release. [Sweep averaging](singlet_modes.md) conserves the class score and preserves its steady readings. The cubic uses the independently specified class register. Neither exposure differentiation nor stroboscopic conservation alone selects that register as physical stress. A proper clock, the [independent physical boundary and volume](physical_balance.md), and a common response law still need identification. An energy including exterior work, a time-dependent action or a different physical preparation is outside the logarithm test.

Replay from the repository root

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.free_switch"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_free_switch"
~~~
