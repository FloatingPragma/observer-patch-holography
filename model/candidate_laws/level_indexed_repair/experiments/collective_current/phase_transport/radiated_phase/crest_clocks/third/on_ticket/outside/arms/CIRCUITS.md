# Do return clocks measure the cost of a trip?

**No single speed works on any of seven complete Level 0 openings if each station has a fixed handling time and the reciprocal work ruler measures travel.** Changing the number of grants cannot repair that combination. These are tests of level-indexed repair v0.1. The final law and a proper-time calibration remain open.

[Plan](LOOPS.md) · [Native purchases](loop_runs.py) · [Return and price checks](loops.py) · [All positive doses](doses.py) · [First deliveries without a fixed delay](PRIORITY.md)

## 2a · What the 38 observers can compare

Start with the [ordinary books](../../../../../../../flight_clocks/contact_clocks/widths/wire/PROOF.md). Match each working issue to the receipt with the same sender, recipient and ordinal. Check the marks. An immediate issue is among the first three after an intake, before the next receipt. Every station retains a unit. If it issues fewer than three it spends all available surplus. Each step in the following comparison is immediate.

One payment reaches h. From that receipt follow two distinct routes to **the very same later payment** out of h. One goes through i and straight back, the other through j and straight back. Suppose a station takes a fixed time b to handle an immediate reply and each directed trip has a fixed duration. Equating the two elapsed times cancels both appearances of h's handling time. Write F for the mean of the outward and return travel times on a contact. Then

    2 F_hi + b_i = 2 F_hj + b_j.

Add b_h. This equates the full return totals on the two contacts. There are 101 distinct pairs of contacts with such witnesses in the first opening and 102 in each other opening. On **each opening separately** these comparisons connect all 54 contacts. This observation after the planned test removes the need to assume a common return duration. Neither directional reciprocity nor a common clock across openings enters the calculation.

Make 38 independent purchases on settled copies for each dose q. Write d(u,v) for issues at v after granting q to u. Match all working receipts, check each subsequent door and check balance at each station. The 532 purchases agree entry for entry under opposite enumeration of independent workers. These are additional runs. The claim that their work measures trips in the opening is under test.

    W_uv² = (d(u,u) + d(v,v) − d(u,v) − d(v,u)) / (3q).

## 2b · Predictions from 37 contacts

If F = g W with g positive then, writing 2L for the common return total,

    W_uv = a_u + a_v,    a_u = (L − b_u) / (2g).

Alternating sums on every even circuit must vanish. The [tree from 0](../../../../../../../flight_clocks/contact_clocks/widths/wire/FLIGHT.md) fixes the other 17 lengths. The table gives failures, the signed sum on 0–3–12–15–10–1–2–7–8–5–0 starting positive, and the least uniform change in length that permits endpoint sums. Values are rounded to the nearest millionth. The opposite receiving priorities at seed 31000 give the same numbers.

| Seed | Stock | Grants | Misses of 17 | First sum | Least change |
| --- | ---: | ---: | ---: | ---: | ---: |
| 10001 | 3 | 96 | 17 | 0.012945 | 0.003246 |
| 10001 | 3 | 192 | 17 | −0.006456 | 0.001715 |
| 31000 | 3 or 6 | 96 | 16 | −0.012950 | 0.003241 |
| 31000 | 3 or 6 | 192 | 16 | 0.001078 | 0.001806 |
| 31000 | 4 | 96 | 17 | 0.019400 | 0.003105 |
| 31000 | 4 | 192 | 17 | −0.001072 | 0.001805 |
| Complete turns | All | Limit | 9 | 0 | 0.001926 |

Even a strictly increasing function of W fails on each finite row. Sort the two alternating sets of lengths on 1–2–7–8–5–16–19–10–1. One list dominates the other term by term with at least one strict inequality. The direction can change between rows. This circuit was found after reading the results.

For the least change, reverse the sign of a on one side of the bipartition. Each allowed sum becomes a difference within a chosen tolerance of W. Round lengths down in units of 10⁻¹². Use integer difference constraints to find a feasible set of station values and exhibit a circuit whose alternating sum rules out one unit less tolerance. These two witnesses bracket the true minimum within two such units. For exact equalities the checker cancels identical squared lengths and otherwise requires the signed interval to exclude zero. The constant ruler passes every test.

## Why changing the dose cannot restore proportionality

The following extension was chosen after the experiment. It is a calculation on the law. Each side of the [complete-turn identity](../../../echo/aperture/TRANSFER.md) starts and finishes with one unit at every working station. Let G invert three times the identity minus the working adjacency. For contact u,v put z equal to column u of G less column v. Then W² tends to R = z_u − z_v. At each station list z at its three destinations, using zero at a collector. Let c be the largest absolute deviation from the mean of those three values.

Two outgoing prefixes starting at the same door differ by complete turns and at most two doors. The complete turns cancel after centring the three values. A pair of deviations sums to the negative of the third. Thus each station contributes at most its c to the absolute error in q W². Summing gives

    |W² − R| ≤ (sum of c over stations) / q.

On 7–8–25–26–17–18–31–28–15–12–23–20–7 one side has six squared limits 2101/3240. The other has three of those and three of 229/360. Thus even a strictly increasing conversion of the limiting ruler fails. At all q ≥ 1732, inserting the adverse ends of the squared intervals before taking roots gives an alternating difference divided by twelve above 0.000963. The bound shrinks with increasing q on each length, so checking the lower endpoint suffices. This argument uses the contacts and one resident everywhere, regardless of starting doors.

For q from 1 through 1731 use the [least-action theorem](../../../../../../../../particle_identification/photon/static_response/target_work/paired_releases/LeastAction.lean). Infer each next door from its last recorded issue. Stage the grants one unit at a time and follow legal issues to the collector. Delaying the other grants gives a legal sequence with all grants available initially. At clearance the issue counts therefore agree with the full service. This does not predict message order. The three distinct door lists reproduce every measured count at both doses. At every smaller dose tested by this calculation at least one of the eight- and twelve-edge circuits forces a uniform error above 0.000390. The circuit bound divides the absolute alternating sum by the number of legs.

These exclusions depend on a fixed handling time at each station and the proposed identification of purchased response with mean flight. They leave variable handling, other rulers and independent clock calibration open. They do not extrapolate to Level 202.

## Replay

Run `python -IBS loops.py` and `python -IBS doses.py`. With native dependencies run `python -IB loop_runs.py`. The [purchase books](loops.json.xz) have SHA-256 `227450155513c4742206c38531db5f50abe6dbcb487e3492d5888f6f90a233bd` as stored. The reader also pins their uncompressed digest and both original opening archives.
