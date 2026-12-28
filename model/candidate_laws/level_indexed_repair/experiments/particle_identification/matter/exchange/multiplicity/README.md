# What a two-port exchange test can identify

The Level 202 counting stations 1301 and 1311 resolve two paid arrivals at one port as well as one at each. On the four equally enrolled openings their split fraction was **2/4** at the primary analyzer and **3/4** after changing one ready door. Each fraction stayed exactly the same when the first input had already been collected before the second was released. The observed overlap-minus-separated excess is **zero** on both instruments. [Native number and timing records](../../../photon/exchange/README.md) · [Raw-book replay](check.py)

| Receiver condition at junction 1676 | Primary analyzer | Changed door at 1285 |
|---|---:|---:|
| Both arrivals before first payout | 2/4 | 3/4 |
| First payout between arrivals | 2/4 | 3/4 |
| First grant fully collected before next release | 2/4 | 3/4 |

The four openings form a prescribed finite ensemble, so the entries are exact fractions for that menu. Each source separately gave two left and two right results in both analyzers. Blank, equal, unequal and swapped marks give the same primary pair counts. The two sources came from different stations. Equal marks and simultaneous arrival establish neither independent copies of one internal preparation nor coherent overlap of its wave packets. In particular the changed-door result already exceeds the ideal balanced distinguishable baseline by **1/4** on the fully cleared input. The measured single-per-trap capacity has independent native controls. [Tagged traps and repeated paid door](../README.md)

The single-input books also test the proposed mixer directly. On **each fixed opening**, both singles choose the same port. The sum of their left indicators is 2, 0, 2 or 0 in enrollment order. For any one fixed lossless two-mode unitary acting identically on unresolved labels, the two left probabilities sum to exactly 1 by row normalization. To reproduce the **deterministic conditional response** of any one native opening, at least one single-input probability would therefore miss by at least **1/2**, even if the proposed splitter were unbalanced. Enrolling the four openings together masks this discrepancy. This is a comparison of response laws on the finite menu. One random draw per input from a stochastic laboratory splitter would not by itself exclude it.

## Exchange sign from two independently prepared copies

Suppose one single excitation enters each port of a calibrated lossless balanced two-port mixer. The mixer acts identically on unresolved internal states, the outputs count both particles without selection, and there is no interaction, residual apparatus memory or external record that distinguishes the two alternatives. Match their external wave packets and prepare independent internal density matrices \(\rho_i,\rho_j\). In the ordinary bosonic or fermionic permutation sectors the internal split effect, on the input port labels, is \((I+sF)/2\), where \(F\) swaps the internal factors and \(s=+1\) for a fermion, \(-1\) for a boson. The two one-at-each-output amplitudes combine symmetrically for fermions and antisymmetrically for bosons. Hence

\[
 P_{ij}=\tfrac12[1+s\,\mathrm{Tr}(\rho_i\rho_j)].
\]

This uses \(\mathrm{Tr}[F(\rho_i\otimes\rho_j)]=\mathrm{Tr}(\rho_i\rho_j)\). A fully distinguishable reference gives \(1/2\). For independent copies of the **same** preparation, purity is strictly positive, so the direction of the excess identifies the exchange sign even for mixed inputs. If the internal dimension is at most \(D\), its ideal magnitude is at least \(1/(2D)\). Orthogonal inputs instead give \(1/2\) in either sector. Correlated inputs can also mislead: a pair in the antisymmetric internal Bell state has swap expectation −1 although its two marginals agree. [Conditional exclusion theorem and finite-capacity premises](../../../../../../../../paper/tex_fragments/PAULI_STABILITY_SELECTION.tex#L91)

## Counting internal modes once the fermionic sign is established

The three split rates \(P_{ii},P_{jj},P_{ij}\) give the squared Hilbert–Schmidt distance \(2(P_{ii}+P_{jj}-2P_{ij})\). Three preparations with self rates one and all cross rates one half are mutually orthogonal pure internal states. More generally, independently sample each port with the same weights \(p_i\). For \(\bar\rho=\sum_i p_i\rho_i\) and mean split fraction \(\bar P=\sum_{ij}p_ip_jP_{ij}\), the populated dimension obeys

\[
 d=\operatorname{rank}\bar\rho\ \geq\ 1/\mathrm{Tr}(\bar\rho^2)=1/(2\bar P-1).
\]

Matching the measured electric charge, spin and external modes across sources is essential to interpret such a bound as a family count. An opposite charge, an opposite spin or an unresolved orbital can also carry an orthogonal label. Modes absent from the preparations do not affect the bound. Assigning electron, muon and tau requires an independent rest-energy comparison on those same charged excitations. The existing finite theorem proves antisymmetry on a supplied exterior matter module; its physical identification is a separate premise. [Exterior theorem](../../../../../../../../Lean/Screen/ExteriorComponentBridge.lean#L137) · [Mass-assignment controls](../../../families/lines/identity/README.md)

**A finite error test.** In each of the overlap and reference runs, independently bound the absolute split-fraction error by \(e_a\) and the fraction of arbitrary contaminated trials by \(\lambda_a\). Count all trials or bound losses within those budgets. The observed difference \(\widehat\Delta\) differs from the uncontaminated contrast by at most \(B=e_o+e_r+\lambda_o+\lambda_r\). If residual external distinguishability multiplies exchange by a calibrated common visibility \(V\ge v>0\), then \(|\widehat\Delta|>B\) identifies the sign for equal independent inputs. For independently pooled fermions, \(\mathrm{Tr}(\bar\rho^2)\le 2(\widehat\Delta+B)/v\). Consequently three orthogonal equal-weight preparations, measured at the ideal \(\widehat\Delta=1/6\), certify at least three populated modes whenever \(v=1\) and \(B<1/12\). Without a lower visibility bound, lost external overlap can imitate additional modes.

Neither native analyzer resolves a nonzero contrast on its enrolled openings. At the changed-door instrument, attributing its separated 3/4 to arbitrary contamination of an otherwise ideal 1/2 baseline would require at least one half of trials contaminated at zero counting error. No such contamination model or visibility calibration is inferred from these records.

Run `python3 -IBS check.py` to read all 84 archived exposures and verify the identities, a correlated-input counterexample and the finite numerical bounds in exact arithmetic.
