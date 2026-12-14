# A vacancy can separate the lower from a connected colour triple

**At count three this happens with probability .062433387498 on the original Level 1 star.** The observers still recover the alternating colour sign. The electric reports distinguish this separation from two independently neutral fragments. This tests the [quartet size comparison](../../research/registered_persistence/SIZE.md). The [scoped persistence proof](SCOPE.md) has only one changed colour and needs no composite.

[Calculation](star_gap.py) · [Readings](star_gap.json) · [Independent check](test_star_gap.py) · [Which links to read first](star_reports.md) · [Prediction from a separate guide](../row_23/price_transfer.md)

## 2a · Three terminal reports

Repeat the [original star preparation](../../research/registered_persistence/quartet.py) on the Level 1 wiring of release 20261203-electric-seams-v1, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. These are simulated follow-ups. At release 0 holds the lower, 16,3,4 hold the alternating three colours, and 12,1,7,8 are vacant. Keep zero exterior, electric writes, and all seven contacts. Match each holder's continuing records including waits. The first three layers serve (12–16,4–7), then 0–4, then (0–16,4–8). Use fresh launches per stop. No intermediate records of position are needed.

At count three compare signed link readings in thirds. Require

    12→16 = 0,      0→4 = +3,      4→8 = +3.

The last reading puts the lower at 8. On this first visit to 8 it necessarily leaves a vacancy at 4. The middle reading excludes a positive at 7, and the first excludes one at 12. Holder 1 has had no turn. So the positives occupy 0,3,16 and are connected. These reports commute with the alternating sign detector. Every visit preserves that sign by [colour symmetry](../../research/registered_persistence/SIZE.md#what-the-small-detector-sees). Count every other result as a miss.

No isolated lower is possible through count two. At 0 it still neighbours 3. If it moves to 4, it neighbours a positive at 0 or 7. At count three a lower at 16 neighbours 0 or 12. An isolated lower remaining at 4 requires 0 vacant, disconnecting 3 from the other positives. Thus a connected triple separated from the lower requires the lower at 8. Connectivity excludes 7 and requires 0. If 12 is occupied, either 16 is vacant or 3 has no path to 16 through occupied holders. This proves necessity of the three readings as well. Dropping connectivity, the total isolated lower probability is .281032901295. The last report alone certifies a subset of those events.

## 1 · A sharp price and an independent probability

Any edge cutting off a nonempty proper subset of the four has nonzero electric reading. Its magnitude equals the absolute net charge on one side, in thirds, by the zero exterior. No proper subset of (+1,+1,+1,−3) sums to zero. This excludes a field-free division on every tree with these boundary conditions at every count. In contrast the [opened nine](../row_13/open_tail.md) can lose an electrically neutral member.

For an isolated lower and a connected triple, at least two edges between them each carry magnitude 3. The two edges inside the triple each carry magnitude at least 1. Thus the squared readings sum to **at least 20**, attained here with (0,0,3,−1,−1,3,0) in priority order. Release has 3. The difference 17/108 is a difference of electric phase rates. Switches and exchange also contribute to the [duration account](../../research/registered_persistence/SIZE.md#when-the-same-interaction-stays-active). No minimum external work or permanent escape follows.

Let p(d) = [(π/4) sin(w)/w]², w² = (π/4)² + (d/216)², for a change d of squared link reading. To pass, both initial contacts stay. Then the lower crosses a positive at 4 and a vacancy at 8. The concurrent turn between positives preserves their support and sign. The unique sequence of charge orders gives

    Pr(pass) = (1−p(1))² p(8) p(9).

The result differs from four exact half probabilities by over .000066. Holding only the 4–8 exchange while keeping its electric wait gives zero. The test independently exponentiates all three complete generators. The tabulated probabilities are rounded to twelve decimal places. An absolute error below .00003 per reading of the pass rate separates the two probability predictions. No archive sample size is assumed.

**Minimality among terminal signed link reports at count three.** Three other accessible outputs differ from the passing vector only on link 12–16, only on the pair 4–7 and 0–4, or only on 4–8, respectively. Each occurs with probability above .031. Each fails. Any two link reports miss one of these disjoint differences. Measuring 4–7 instead of 0–4 and requiring zero also works. This result concerns exact classification on one launch.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_04
.venv/bin/python -B -m "$m.star_gap"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_star_gap"
~~~
