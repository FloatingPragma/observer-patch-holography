# A second measurement at the same sector

**2a · OW-03.** Observer 5170 sees sector zero, the same entire signed record and the same delivered packets on two trials. A single local grant separates them. Even the totals through each contact after the grant agree. Within the [smallest autonomous clock fit](SECTORS.md) the answer distinguishes a relative phase at fixed frequency populations. A classical prediction from the payment paths works as well.

[Registered transfer test](BIT_PLAN.md) · [Replay](bit.py) · [New native books](bit.json.gz) · [Timing assumptions](README.md#which-timing-assumptions-matter)

## What to ask

Use the [same opening](README.md), bounded Level 202, seed 1477, placement zero and stock one. Clear 8,192 each at 732 and 2124. Release a single unit on each new copy. Use a separate copy to ask the following question at the first or fourth new receipt, credits 216 and 219 on this preparation.

**Give 5170 one unit before it issues. It issues twice. Does it hear from 4947 before its next issue?** Count yes even if 4945 also replies. The same detector uses no release, occurrence number or elapsed time to decide. The experimenter selects which occurrence to probe. The intervention changes the continuation.

| Release | Credit 216 | Credit 219 | New postings 10, 11, 12 when probing 219 |
|---|---|---|---|
| 3142 | Yes | No | From 4945, issue, from 4947 |
| 5636 | Yes | Yes | From 4947, issue, from 4945 |

On the untouched trials the two complete inputs at 5170 match. On the funded 219 copies **only postings 10 and 12 differ** in the thirteen new entries. Both receipt priorities give the same answers. Among the 17 initial releases, 29 unordered pairs have matching totals by signed contact and opposite answers. In 23 pairs just those two postings differ.

This bit and the original panel were chosen after seeing the returns. The earlier [question about 4947 alone](SECTORS.md#what-can-distinguish-the-explanations) fails on the identical starting state. Including both payers in the yes case is essential. The full first intake still carries more information than the proposed clock.

## What the detector measures in the fit

Assume the same initial clock state, free unitary evolution and sharp sector readout with the [local delay calibration](SECTORS.md). Leave the time from 218 to 219 free on each release. Use the eight-dimensional fit with positions labelled 0,1,1,1,2,2,2,0. At 216 the position is 0. The sector data force position 7 at 219 on 3142 and position 0 on 5636. Both have sector zero with certainty.

In an eigenbasis of the one-delay unitary, the eight position states have components, up to conventions for phases and an overall factor of modulus one,

$$
  v_j(k)=8^{-1/2}\exp(2\pi i jk/8),\qquad k=0,\ldots,7.
$$

Each position has probability 1/8 on every eigenphase. Switching from position 0 to 7 changes neighbouring components' relative phase by minus one eighth of a turn. The two positions are orthogonal. The yes effect $|v_0\rangle\langle v_0|$ gives precisely the measured answers. In fact its restriction to the sector-zero space is forced if a fixed effect in the minimal fit gives the two sharp answers. Positivity forces eigenvalue one on position 0 and zero on 7. On the four intermediate releases, where the sector data alone permit either position, the yes reading then selects 0.

This is a fit to the stated questions at the selected stops. The sector and the bit commute in this description. The phase statement is relative to the fitted frequency basis. There is no independent measurement of that basis here. A counter reading the order of returns also gives the answers. The [equal-exposure control](SECTORS.md#what-can-distinguish-the-explanations) still rules out extending a constant payment price through the missing interval.

## Change the preparation after fixing the bit

Apply the [registered protocol](BIT_PLAN.md) to the 312 changed cases from the [earlier transfer test](../TRANSFER.md). Select with untouched paths alone. Require the first two and the fourth and fifth return paths to have separate interiors in each pair, the same starting doors and the specified route back through 4945. Require the measured length patterns below, counting half the path lengths. The test predicts the bit from those counts. Transferring the corresponding durations is an additional hypothesis.

| First two gaps | Fourth and fifth | Cases | First mark | Fourth mark |
|---|---|---:|---|---|
| 1, 3 | 1, 3 | 36 | Yes | Yes |
| 2, 3 | 2, 3 | 40 | Yes | Yes |
| 3, 3 | 4, 3 | 72 | Yes | No |

Both predictions agree with all 148 native pairs at each priority. In 112 of the 148 preparations the extra clearance advanced 5170 by three receipts and in 36 by zero. The sector therefore repeats, even though the absolute credits can change. Each launch uses a fresh copy of that clearance. These include repeated paths. The added cases change the preparation, without supplying new independent phase values.

**Outside that selection**, all 164 changed cases give no at the fourth mark. At the first mark 84 give yes and 80 give no. Even a constant starting bit fails there. Separately, on the 477 remaining original starts, 324 have separate paths at the first mark and all give the predicted yes. Among the 153 with shared workers seven give no. These totals use the signed replay with the same result at either priority.

Run `python3 -IBS bit.py`. It checks the original pairs at both priorities, replays each transfer and matches 608 additional signed books. Those books cover both questions on all 148 eligible changed cases and an example of each of the eight distinct first path pairs among the 477, each at both priorities. With model dependencies `python3 -IB bit.py --native` repeats the new purchases.
