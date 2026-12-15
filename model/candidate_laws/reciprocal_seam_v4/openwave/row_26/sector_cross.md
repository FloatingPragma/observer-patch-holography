# Can changes of a shared colour sector measure equilibrium traffic?

**A sharp first label changes the final frequencies even on the repeating preparation.** The discrepancy has a positive lower bound for *every* singlet with the same uniform local triple. A symmetric comparison can be reconstructed, but it responds to two changes invisible in the local entropy and fails the proposed area calibration too.

[Exact tables](sector_cross.json) · [Construction](sector_cross.py) · [Direct replay and control](test_sector_cross.py)

## 2a · A shared sector before and after five records

Use the [nine holders](nested_screen.md) of release 20261203-electric-seams-v1, Level 202 radius 3000, seed 2026120202, manifest SHA-256 4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47. This simulated follow-up uses supplied singlet preparations, three equal-charge colours and the same exterior. Orient each trial by the mark before DG. Count continuing records including waits through DG, GH, GI with BC, CD with BF, DE with AB.

At the start and end ask GHI or BFA for its whole three-colour symmetry sector, symmetric S, alternating A or mixed M. Supply sharp projections that leave coherence within each answer, including between the two mixed copies. Include all attempts. Either the triple or its complement can read the label because the two colour representations are conjugate on the singlet. The complementary projectors act identically on it. This is stronger apparatus than a common-basis colour word and different from the [two-class entropy reader](class_screen.md).

Write \(J_{ij}\) for the joint frequency of i first and j last. On fresh unprobed copies the blank frequencies at either cut are \((10,1,16)/27\). At the same blank the actual two-answer predictions are

| End | S to M | M to S | A to M | M to A |
|---|---:|---:|---:|---:|
| GHI | .16460905 | .06372954 | .01646091 | .02496504 |
| BFA | .16460905 | .05939341 | .01646091 | .02295554 |

There are no direct S to A or A to S transitions. Detailed balance would require each pair of opposite entries to agree. Even equality of the first and last distributions forces that here. The larger mismatch exceeds .09 throughout the four-drive box below. Absolute errors below .045 per measured joint frequency suffice for that test. As a positive control the uniform mixture on the 42 global singlets gives **10/189 for all four entries**, passing this one-step balance test on the same apparatus.

## Why no exterior can repair the uniform blank

For the chosen end only the boundary swap X on DG or BC contributes between the two sector questions. Internal turns commute with the sector projectors, and contacts before the boundary are disjoint from its four sites. For \(i\ne j\),
\[
 J_{ij}=\tfrac12\langle P_i X P_j X P_i\rangle .
\]
The sign of i in the turn \((I+iX)/(1+i)\) drops out. Reversing just that phase does not measure the reverse conditional history.

The untouched outer pair HI or FA keeps its parity through X. Write its swap as L. On the whole singlet \(P_S X P_S=-P_S/3,\ P_A X P_A=P_A/3\). Indeed the completely symmetric and alternating projectors on the four sites vanish. An alternating four needs four colours, and a symmetric four cannot be completed to the nine-site singlet of shape \((3,3,3)\). Expand each four-projector by the four possible locations of the external site and sandwich by the corresponding triple projector. The three exchanges give equal terms. The [test](test_sector_cross.py) also verifies the identities on all 42 columns.

For \(i=S,A\), the operator \(R_i=(9/8)P_M X P_i X P_M\) is a projection by the two sandwich identities and conservation of outer parity. It lies in the even or odd part of M respectively. Thus
\[
 J_{iM}=\tfrac49 p_i,\qquad J_{Mi}=\tfrac49\langle R_i\rangle,\qquad
 R_S\le P_M(I+L)/2 .
\]
At any uniform triple the even mixed part has probability \(8/27\). Hence \(J_{SM}-J_{MS}\ge 8/243\) regardless of any exterior correlations. This is a constraint on the specified measurement. It does not require the unprobed release to be steady.

## A one-setting control that distinguishes all four dials

Use the [cosine directions and both invisible changes](singlet_modes.md#held-controls-on-the-calibration) on the repeating blank, with \(\sum_{k=1}^4 |t_k|\le1/16\). At **both** ends retain just “symmetric?” before and after. The coarse no branch gives the same no-to-yes frequency as M to S because A cannot reach S. The disjoint questions can be combined. The final effect for GHI pulls back to DGHI, that for BFA to CBFA. Thus neither initial question changes the other end's marginal comparison.

With rows \(p_S,J_{MS}\) at G and then B the exact four-by-four slope matrix is invertible. Subtract the blank and multiply by the [recorded inverse](sector_cross.json). A uniform error \(\epsilon\) on the four differences costs less than \(1866\epsilon\) on each recovered dial. The other entries test the calibration. In particular the two invisible changes have zero static sector slopes at **both** ends but give

| Invisible direction | \(J_{MS}'\) at GHI | \(J_{MS}'\) at BFA |
|---|---:|---:|
| First | +.000478645 | −.002110104 |
| Second | −.000308825 | +.002090116 |

For high minus low at ±1/16 divide by eight. Errors below .000019 per arm on the joint frequencies resolve the four signs. No archived precision is assumed.

## A reversible comparison and its physical limit

For a stationary input use \(R_{ij}^{\rm sym}=\mathrm{Re}\langle P_i F^\dagger P_j F\rangle\) with F the full sweep. Its two marginals are p. S and A cannot exchange, so the table is symmetric. The off-diagonal entries equal \((J_{ij}+J_{ji})/2\). For i an extreme sector, expand the mean square of \(P_i-F^\dagger P_i F\). It equals the sum of the two sharp crossing frequencies and also \(2(p_i-R_{ii}^{\rm sym})\). Set each diagonal to p minus the off-diagonal row sum. The exact check at all eight vertices bounds every diagonal above .015 on the tested family. This reconstructs a nonnegative table of symmetrized comparisons. Simply pooling the sharp table and its transpose would change the marginals. The reconstruction does not establish undisturbed classical histories.

**2b · Test of a proposed area reading.** Suppose a fixed-volume comparison admits the whole four-direction family and identifies the [class response](physical_balance.md) \(\eta\,dA=dZ=k\,dw\), \(k=3\ln3/10>0\). Consider a sum of sector-change frequencies with fixed nonnegative weights, even allowing both ends, different weights in each direction, a positive gain and a constant offset.

* At each end \(dp_S=dp_A=-2dw/3\) and \(dJ_{MS}=dJ_{MA}\). The latter follows either from the exact tables or from the [antiunitary](singlet_modes.md) exchanging S and A on these even directions. The two invisible rows above are independent. Their required zeros force the total incoming weight at each end to vanish. This already excludes any nonzero symmetric crossing cost on either table.
* The remaining directed contributions from the extreme sectors have derivative \(-8dw/27\) per unit weight, the wrong sign. The [two independently varying ends](matched_sources.md) prevent cancellation by the other end.

More generally a differentiable function of these **marginal** transition tables matching the required derivative must discard the independent incoming changes to first order. It can then use the static probabilities. Joint correlations between ends, an independently varying volume, a different instrument or a separate physical boundary survey are outside the exclusion. Sector motion alone supplies no proper lengths, stationarity of a physical surface or gravitational strength.

Replay from the repository root

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.sector_cross"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_sector_cross"
~~~
