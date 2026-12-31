# Can late observers tell what changed at the source?

**Two groups distinguish all 21 placements of up to two extra units on a five-site path when 516 saves one early answer.** Without that answer three pairs of placements agree on every late phase reading up to a change of origin. The [clock comparison](RATES.md) shows why even a large shift gives no persistent rate change at either terminal.

These are prepared instruments on complete Level 3 under level-indexed repair v0.1. The final law remains open. The source is a change of opening grants. The experiment leaves charge, particle identity, proper time and rest energy open.

[First plan](PLAN.md) · [Second plan](PAIR_PLAN.md) · [Contact lists](design.py) · [One-unit reader](read.py) · [Two-unit reader](pair.py)

[Two frequencies and a false interval](FRINGES.md) · [Three clocks separate the date from the disturbance](THREE.md) · [Five directions measure an interval without the initial settings](LOCAL.md)

## 2a · What reaches each reader?

The first group reads 370, 609 and 530. The second reads 282, 527 and 516. Each group links its three intakes by the matched payments along its [route](PLAN.md). The receivers differ. The routes share some links, and both groups use the same calibration and the same early answer when available. They are two checks on an opening.

Each terminal looks back one full period and reports the position of its one missing payment. The first paid sides of eight sites are supplied at commissioning from their books. These sides fix the positions for an opening with one resident each, by the [cyclic payment rule](../period.py). Subtract the travel offsets along the two routes. For an appointment with starting ticket number k, the three calibrated positions are

\[
      (k\bmod 3,\ k\bmod 8,\ (k-W)\bmod144).
\]

Only these positions go to the late reader. The starting ticket, seed, funding and raw books are kept out of its decision. W sums the weights below with multiplicity.

| Receiving site of the grant | 275 | 524 | 537 | 542 | 541 |
|---|---:|---:|---:|---:|---:|
| Weight | 1 | 3 | 8 | 21 | 55 |

## 1 · Why the reader can lose information

A complete rotation at site i pays three times. Three times its weight equals the sum of its internal neighbours' weights modulo 144. Carry the difference between the payer and recipient weights for the doors already used in a partial rotation. Outside recipients have weight zero. Each issue then preserves the total of weighted spendable units and these partial sums. The steady outside inputs add 143 per turn. Adding W delays the periodic pattern by W places. The [test](../../../../../../../test_phase_source.py) checks entry into the same phase-indexed orbit by turn 62 for all 243 long-path hand settings and all 21 placements. Every long window in the second comparison begins at turn 73 or later.

In the first comparison the reader expects at most one extra unit. Three and eight jointly give k modulo 24. The six weights including zero differ modulo 24. On the 32 openings the reader gets all **5,376** promised answers right, including the appointment modulo 144. Removing either short reference leaves a tie for the blank. Two units at 275 give 896 rejected readings. One each at 275 and 541 give 896 false single-site answers. For 256 matched appointments the books give exactly the same three positions as one at 537 taken 48 places earlier. The first plan tested these failures explicitly.

## 2b · What one early answer adds

In the second comparison admit all 21 possibilities. The three pairs in the [plan](PAIR_PLAN.md) are the only ambiguities. A shift of k by the corresponding weight difference preserves the three positions. Once periodic, **every** later position advances by the same increment in both alternatives. Waiting for more cycles of those same signals cannot separate them.

Observer 516 saves whether 541 paid it in the intake containing its first receipt from 519. With 542 starting toward 541 and 541 paying 516 last, this reports whether 542 or 541 received an extra unit. The signal follows from two ordinary inputs at 541 and a possible third spendable unit. Turning 541 to pay 516 first makes every answer yes.

| Starting direction at 541 | Comparisons | Tied with late positions alone | Tied after the report |
|---|---:|---:|---:|
| Toward 542 | 24,192 | 6,912 | 0 |
| Toward 516 | 24,192 | 6,912 | 6,912 |

All answers include the actual preparation and k modulo 144. Every unique answer is correct. The 144 appointments per group overlap. The two priorities reuse a seed. Both reports use the same opening, and the saved answer must reach the group using it.

An alternative instrument can retain a coarse position on its own reference counter. Divide k modulo 144 into six consecutive bins of 24. This works in all cases. **Six answers are necessary** for any preselected report of k alone. Each of the 24 sets of six possible starting positions contains 15 pairs. Every pair occurs among the actual ties for some choice of grants, giving 360 distinct pairs per group per setting. The report must separate every pair within a set. The one-bit answer escapes this bound because it measures the source directly.

## Replay

The first [acquisition](settle.py) and the [second](pair_settle.py) keep the total stock at 10,200 and the original five marks. Each compares fingerprints of the complete settlements under both independent traversal orders. The archives retain the prefixes needed for the local readings. Their compressed SHA-256 values are pinned in the readers.

Run `python -IBS read.py`, `python -IBS pair.py` and `python -IBS rates.py` here. With NumPy and a C compiler, `python -IB settle.py` and `python -IB pair_settle.py` repeat the settlements and compare the saved records.
