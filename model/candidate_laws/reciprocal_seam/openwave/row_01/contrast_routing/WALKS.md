# Can two observers read a weak exchange on one history?

**Yes.** On the [same Level 1 opening](README.md#source-and-receivers), 10 and 11 each read the change in their outward sum between the completed strict birth and an exchange. One records +3 and the other −3 in thirds of the registered electric unit. Reversing the exchange on that very copy gives the opposite pulses and restores every stock and link. Neither observer needs to choose the first orientation. A longer route gives the same two changes even though other owners record fractional pulses on the way.

This follow-up uses the same source and booked full exchange, with no coherent control. The paths are supplied appointments on fresh copies. The archive recorded only the zero-current branch of the original contact. The measured quantity here is a **change** between two observations in one history. The comparison does not set the charge of a lone stock relative to a vacancy. [Records](walks.json) · [Replay](walks.py) · [Independent Collider check](walks.mjs)

## Make the same exchange by a second path

Starting after the strict contact, exchange successive neighbours to the end of a simple path. Repeat all but the last exchange in reverse order. The final stock originally at the far end returns to the start, while every intermediate owner recovers its own stock. On every directed link of the path, the net outward change equals the gain at the first site. This follows by adding the two exchanges on that link, or by cancellation at each intermediate owner. No other link changes.

| Route | Exchanges | Change at first owner if 11 held L | If 11 held U |
|---|---:|---:|---:|
| 10–11 | 1 | −3 | +3 |
| 10–36–39–37–9–6–7–4–8–11 | 17 | −3 | +3 |
| 11–9–6–7–4 | 7 | +3 | 0 |

The long route crosses three vacancies. Every stock stays single throughout the last route. In that seven-exchange experiment, when 11 held L the first owner of each booked edge recorded, in appointment order, +3, +4, +4, +3, −1, −1 and 0. The last three exchanges use the original edge orientations for these readouts. Owners 6 and 7 each recover a colour stock. On the other herald, the intermediate pulses still include +1 and −1 despite zero net change everywhere. An observer counting only the last readings would miss those fractional transfers.

The [source receipt](source.json) identifies the complete chart and release `20261203-electric-seams-v1`, Level 1 manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The two readers agree on 120 histories, counting both heralds, both coins, six colour assignments and all five schedules including their returns. Those are all input cases of this comparison, not independent statistical samples.

## Which inventories must return?

Let U, L and the double carry responses $u,l,d$ relative to a vacancy. Each strict write conserves the sum when $d=u+l$. Write $W=n_U+n_L+2n_D$ for weak load and $N=n_L+n_D$ for the lower occupancy. For any fixed cut, the subtraction of two recorded outward sums gives

$$
\Delta Q=u\,\Delta W+(l-u)\Delta N + \sum_j c_j\Delta n_{C_j}.
$$

Indeed each term of an exchange or strict write changes the outward reading by the incoming stock difference. Interior links cancel. A fixed initial residual cancels as well. This identity requires a common response throughout the history and no untracked drive. When weak load and each colour count return, the result is an integer multiple of the signed weak gap. For equal colour responses it suffices that the total colour count return. The double and vacancy counts can change.

A direct example compares the opening at {10,11} with its reading after the strict contact and the exchange 11–8. The cut starts with a double and a vacancy and ends with two singles. Its weak load stays two at both readings. Owner 8 keeps weak load one. The two cut changes are (+3,−3) on the L-at-11 outcome and (0,0) on the other. The [tests](test_walks.py) check the implication on every subset of the eight occupied or source sites at the end of each schedule.

## Keep the crossings in the comparison

On the same stock preparation, exchange 10–11 and 9–6 once each after birth. Read A = {11,8,9,4}, B = {6} and P = {10}. When 10 holds L, 11 holds U. The first exchange brings L into A and sends U to P. The second brings one colour from B into A and sends U to B. On the registered assignment A, B and P change by **−2, −1, +3** in thirds. On the opposite herald they change by **+4, −1, −3**. One cannot infer whole-gap changes for each cut from single loads alone.

To check dependence on the electric rule, retain both heralds and all exchanges and vary just the weak assignment. Use four times the registered gain so $d=-12$, $c=4$, $u=-12t$ and $l=-12(1-t)$. The deployed setting is $t=0$. At nonzero $t$ the three prepared U stocks acquire a charge. Each control subtracts the opening on its own copy and checks that every initial residual is preserved. No absolute balance is claimed for these alternatives. They are arithmetic comparisons with changed currents, outside the deployed Collider.

| Setting | Weak gap magnitude | A, B, P changes with 10 holding L | With 10 holding U |
|---|---:|---|---|
| 0 | 12 | −8, −4, +12 | +16, −4, −12 |
| 1/12 | 10 | −5, −5, +10 | +15, −5, −10 |
| 1/4 | 6 | +1, −7, +6 | +13, −7, −6 |
| 1/2 | 0 | +10, −10, 0 | +10, −10, 0 |

Write $g=l-u$ and $h=c-u$. The first orientation gives $(g+h,-h,-g)$. The first two changes are equal exactly when $g+2h=0$, or $t=1/12$. Reversing the weak orientation replaces $g$ by $-g$ and leaves $-g+2h=20$ at every setting. The two half-gap changes arise from an uncompensated colour crossing in a changed comparison. They are neither two half-parent charges nor a division of the weak stock.

Even if all colours stay put, weak load matters. At $t=1/4$ the strict contact alone can give +3 at 10 and −3 at 11. Both magnitudes are half the weak gap. Each of these two singleton cuts has changed its weak load by one. This example also shows the limitation of using the direct exchange for an absolute calibration. Its magnitude is $|1-2t|\,|d|$. Integer transport relative to that exchange cannot by itself force equality with the independent parent unit.

## Reproduce

From the RER root, first verify [the common chart](README.md#reproduce). Then run the two readers and tests.

~~~sh
row=model.candidate_laws.reciprocal_seam.openwave.row_01.contrast_routing
.venv/bin/python -B -m "$row.walks"
node model/candidate_laws/reciprocal_seam/openwave/row_01/contrast_routing/walks.mjs
.venv/bin/python -B -m unittest "$row.test_walks"
~~~
