# When a signed pulse and a charge move together

**The pulse changes the position of the charge on the same release.** Nobody hands the pulse records to the charge or chooses an angular delay. An echo and the shift at one separation predict the shift two separations farther away. On this preparation the first position response fails a necessary sign test for universal inverse-square attraction.

[Position probabilities](first_push.json) · [Registered turns](first_push.py) · [Exact path checks](test_first_push.py) · [Finite algebra in Lean](FirstPush.lean) · [Echo on the same guide](../row_27/material_ping.md) · [Remote phase check](../row_27/free_ping.md)

## 2a · Preparation and local records

Use the Level 4 contacts of `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. On both paths alternate A on even links and B on odd links. Count continuing local writes, including waits, from release. The wiring and priorities are deposited. These are simulated follow-ups with supplied launch, isolation and detectors.

    E    1939 1937 1948 1942 1943 1941 1949 1946 1969 1980 1974
    slot    0    1    2    3    4    5    6    7    8    9   10
    D    1207 1204 1192 1236

Place lower 5 symmetrically on 8,9. Other slots carry 1. Use +2 on the links to the left of the lower and −2 to its right, oriented along E. D has zero flux. A lower exchange changes the corresponding electric write. All path prices are constant in the electric part of the generator. The [receipt](first_push.json) balances every configuration with parked lowers at 0–3 and 1 at holder 4. No field or other material contacts intervene.

Use the shortest sampled [real signed launch](mark_limit.md), with N = 960 sweeps per label unit, width 1/N and just one nonzero coefficient \(g_{360}\). With \(t=\sqrt\pi\,g_{360}\), prepare blank and occupied branches in ratio \(1:-i\sigma t\), with fair hidden sign σ. In the occupied branch replace one 1 by colour 2 on each path. Use the even vector on E slots \(8-2d,9-2d\), and amplitudes (1,1,−1,−1)/2 on D. The lower is the same on both branches. The comparison blank keeps the lower and omits both marks.

On separate copies measure the chance c of no mark and the chance p of colour 2 at the right end of the E launch just after A. At any chosen stop the E holders compare lower positions. Keep all outcomes. Subtract the blank mean position from the live one, counting positive **away** from the source. Reversing the preparation reflects this sign convention. No intervening measurement enters the position trial.

### A source calibration that still works at contact

At the end of the first AB sweep compare the X sign on the **trailing** E slot with the polarity-corrected X sign of one uniform D slot. A letter outside the 1,2 plane gives a fair sign. Use independent copies and tap choices with the same σ. Multiply the two signs on each copy to give one report. Let Q be the mean product of the two reports. Averaging just one report over σ would give zero.

Write \(a=(1-i)/2,\ b=(1+i)/2\). Each active turn, after the common electric phase, is \(aI+bS\). The overlap with the D pilot after AB is a. Projecting the E mark onto its trailing slot leaves exactly the blank lower wave times \(a/\sqrt2\) or \(1/\sqrt2\) if that slot waits at the wall. That slot never faces the lower on B. Since \(\Im(a^2)=\Im a=-1/2\), the conditional pair mean is \(-\sigma ct/(2\sqrt2)\) in either case. Hence
\[
 Q=c^2t^2/8,\qquad p=4Q/c,\qquad E=2NQ/c^2 .
\]
The independent centred-difference calculation gives the same \(E=Nt^2/4\) because the two derivative samples are at labels \(1/2\pm1/N\). This is the source moment in the specified clock units. No continuum approximation to a one-sample pulse or identification with rest mass is needed.

## Predict the first possible change

Just after A write L,R for the lower amplitudes on its facing and trailing slots. Let \(\Delta_d\) be the change in mean position after **d+2 writes from release**. Every earlier position distribution agrees with the blank. At d+2 only slots \(9-d,10-d\) change, by \(-\Delta_d,+\Delta_d\). Thus the same number gives the change of the second difference of mean positions across those last three stops. The registered update gives
\[
 \boxed{\Delta_d=\frac{p}{4^d}\left[(d-1)|L|^2-2\Re(a\bar L R)\right].}
\]
This is an ensemble measurement at the first opportunity for interference. The elapsed time of that opportunity varies with separation.

**Why.** Translate the lower cell to 0,1. The leading pulse site is \(1-2d\). No earlier gate acts jointly on the two supports. The first shared gate at write d+1 is on \((-d,1-d)\). The only incoming amplitudes that can meet there are the two extreme paths. The pulse weight at that front is \(p|b|^{2d-2}\). The facing lower amplitude is \(U=b^{d-1}L\). That gate changes neither outgoing lower probability relative to the blank. At its right neighbour \(2-d\) the lower amplitude is
\[
 W=b^{d-1}[-(d-1)bL+aR].
\]
From L there are d−1 paths with two consecutive stays, using \(a^2=-b^2\). From R the first move must be a stay. The unmeasured mark now distinguishes two lower alternatives only partially. At the next write the change in the right bin per unit of incident pulse weight is
\[
 |baU+a^2W|^2+|abW|^2-|baU+aW|^2=-\Re(\bar U W)/2 .
\]
The left outer pair has no second lower path to interfere with. All more distant position probabilities stay unchanged. Substitution gives the formula. The derivation needs disjoint incoming cells, a product probe and enough room for the contributing paths. The trailing probe site must have a neighbour to turn with. The [tests](test_first_push.py) independently add paths with exact dyadic amplitudes for d = 1…9, including phase and source-tail variations.

### A prediction without estimating a force

On fresh copies let \(H_d\) be the [ordered meeting and first return](../row_27/material_ping.md) at the source edge. Its clock starts just after A. The first possible return is at \(2d-1\), with \(H_d=p|L|^2 2^{2-3d}\). At d=1 this is a contact only. Keep the same tip and lower preparation when translating the source. Eliminating the unknown phase gives
\[
 4\Delta_{d+1}-\Delta_d=2^{d-2}H_d,\qquad
 16\Delta_4=\Delta_2+2H_2.
\]
[Lean](FirstPush.lean) checks the interference calculation, substitution, finite mixtures, predictions and opposed sign test. The contact and echo path identities are the physical inputs.

For the symmetric lower \(L=R=1/\sqrt2\) the sign calibration gives E = 30.7126091 and p = .056725487. The echo alone at d=2, together with the null position change there, predicts both later changes.

| Cells d | Echo age after A | Echo fraction | Position stop from release | Shift in links |
|---:|---:|---:|---:|---:|
| 1 | 1 | .014181372 | 3 | −.007090686 |
| 2 | 3 | .001772671 | 4 | 0 |
| 3 | 5 | .000221584 | 5 | +.000443168 |
| 4 | 7 | .000027698 | 6 | +.000221584 |

These are calculated expectations. The last prediction has absolute error at most \((\epsilon_{\Delta}+2\epsilon_H)/16\) for corresponding input errors at d=2. Testing the identity also costs the uncertainty of the held reading. Changing only the lower phase to \(L=-R\) preserves all four echo rates but reverses the first shift and lifts the null at two. Moving the source to the opposite side of a central lower reverses the signed displacement in path coordinates. The [receipt](first_push.json) also includes two load controls and the later position distributions. At the null a [local colour comparison](../row_23/exchange_action.md) still detects exchange. The [sender alone](../row_27/free_ping.md) can predict the shift without observing the encounter.

## 2b · What fails and what remains open

If this onset reading, with one positive conversion, were a stationary inward response \(-K/r_d^2\) with K positive, then \(4\Delta_{d+1}-\Delta_d\) would be nonpositive whenever \(r_{d+1}\le2r_d\). The pulse return makes it strictly positive for the measured cases. This rules out that particular identification, even for mixtures with the same preparations across d. The apparatus measures a collision. A universal gravitational contribution could still require a different comparison.

There is no programmed distance or report handoff here. The [earlier four-report detector](four_taps.md) used both. Neither a cell index nor the first opportunity for a colour return is by itself a proper radius. A stationary gravitational inference still requires a physical free-release observable with the same source calibration. See also the [wide-pulse test](wide_push.md) and [common appointments](relay_slice.md).

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.first_push` from the repository root.
