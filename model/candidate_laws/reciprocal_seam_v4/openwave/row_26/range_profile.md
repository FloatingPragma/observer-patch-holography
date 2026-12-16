# One earlier range resolves a hidden source

**At write six each pooled range agrees across arms while every interior site
gains exchange.** One earlier reading recovers the whole source profile
on these matched preparations. It also predicts a fourth reading excluded
from the inversion.

[Calculation](range_profile.py) · [Weights and contrasts](range_profile.json) ·
[Interval proof and replay](test_range_profile.py)

## 2a · Which records are compared?

Use the [seven named holders and steady pairs](charge_profile.md) on 1235,
Level 202 r13952, seed 2026120202, shot zero, release
`20261203-electric-seams-v1`, manifest SHA-256
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
These are simulated follow-ups. On fresh copies the six neutral holders
compare the odd changes c on 34 and b on 23. Their changes repeat after
two neutral layers and match on 1256 at both cuts. Thus

    Δq = (0,b,b+c,b+c,b,0),    ΔQ = 2c+4b.

On other copies start a single colour at X. Count continuing writes from
this release, including waits. Use the [pooled colour sign](colour_range.md)
at one terminal stop per copy. Keep every attempt, with no earlier
observation. Write Mᵢ(t) for the **change** in mean square about reference
i at write t. Only this mean enters. The calculation replays the pooled
angular signs independently of the following calibration. Given the
endpoint, the expected scores in order 1,…,6,X are

    3   (s,1,0,1,s,1+2s,1)
    4   (1+2s,s,1,0,1,s,s),     s = 2 + 2/√5.

The proof uses this exact colour standard, common gains and the
[registered transfer](charge_profile.py). It does not estimate the
standard from the two means being tested.

## The missed response

On both arms mix the F, R and V₀ pairs with the same probabilities

    (.236726119, .758183956, .005089925)   rounded.

Use I/20 ± D/4096 for the selected direction D. Keep the lottery
unrevealed. Both M₃(6) and M₄(6) vanish. Yet c=.000115589,
b=.000185104 and ΔQ=.000971592. For the exact lottery form two rows
of range changes per unit F,R,V₀ at six. Append (1,1,0), solve against
(0,0,1) and normalize the solution by its sum. The determinant exceeds
102 and every normalized weight exceeds .005. Use the solve itself for exact equality.
Rounding the mixture introduces a small residual.

Even a nonlinear function of those two means cannot identify ΔQ.
The same means would be reported on two identical copies of the
midpoint preparation. With the single pooled binary sign per trial
and its angle discarded, equal means also give equal sign laws separately
at the two settings.

## Minimal recovery with the same detector

Take x = (M₄(4), M₃(6), M₄(6)). Multiply by the rows below. Use the
full [receipt](range_profile.json) for evaluation. The last column
bounds propagated error at absolute error ε on each contrast.

| Output | First | Second | Third | Error |
|---|---:|---:|---:|---:|
| c | −1.796408 | .257789 | .076347 | 2.131ε |
| b | −2.876758 | .626788 | .185630 | 3.690ε |
| ΔQ | −15.099846 | 3.022732 | .895216 | 19.018ε |
| Held M₃(5) | .246158 | .162613 | .169745 | .579ε |

For the lottery M₄(4)=−.0000643445 and the held M₃(5)=−.0000158389.
The held discrepancy costs 1.579ε including its own measurement.
At ε=.000009 per contrast this is below the held signal. For four
independent contrasts with 2⁴⁸ signs per arm, applying Hoeffding directly to
each difference gives simultaneous sampling error at most
40.5√(ln(8000)/2⁴⁸) < .00000724 with failure probability below .001.
This calculation uses the bounded sign score and exact means.
The allowances assume
exact calibration and inference weights. The interval check bounds
each deposited coefficient error by 10⁻¹². Count uncertainty, changes
of gain and preparation errors need their own allowances.

**Why three.** Use the [four matched directions](regional_null.md).
U affects none of these means by the [complement argument](charge_profile.md).
Through three writes all contrasts vanish. At four and five only
2,3,X can change. Conservation of total probability gives
M₄=(s−1)M₃ there. This leaves four distinct rows up to scale, the
three inputs and the held comparison. In F,R,V₀ coordinates the input
determinant is below −13. Appending ΔQ=(2,2,0) to any two of the
four rows gives absolute determinant above 4. The tests check these
bounds with 192-bit intervals from the integer fluxes. Each missing
direction is realizable by small opposite perturbations of I/20.
So three are necessary among fixed choices of these pooled means through
six. Retaining angle, position or earlier outcomes on a trial changes
the comparison.

## 2b · What the two origins exclude

Any [common positive enclosing response](profile_area.md) assigning
positive weight to at least one of sites 2–5 would distinguish the
lottery pair. Using just these two write-six means for that response
fails even with an unknown common conversion. The third reading
calibrates the exchange on a fixed colour ruler. Independent evidence for
a change of physical area at fixed volume, a proper clock or a
gravitational strength remains necessary.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.range_profile` from RER.
