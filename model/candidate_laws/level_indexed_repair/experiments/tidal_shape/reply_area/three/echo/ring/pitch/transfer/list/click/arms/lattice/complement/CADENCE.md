# Predict periods, round trips and work without a common time origin

**2a and 2b · Bounded Level 202, seed 1486.** Give 19 and 40 their payment histories and the order of the planned operations. Hide the opening, the grant times and the spacing of the sample windows. From early records the two observers locate the later windows on their own clocks. One table measured in the [64-turn experiment](README.md) predicts all the readings at each of **23,360 later windows** when the laboratory changes the pace and reverses the order of the 36 test commands.

[59-turn records](shift59.json.gz) · [83-turn records](shift83.json.gz) · [Acquisition](vary.py) · [Reader](cadence.py) · [Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=hidden-pace)

## What a forecast looks like

In a release starting with no extra units on the six workers, 19 finds a spacing of 59 turns from the early returns. One turn is three local issues. The first center at 19 is turn 30. The last report by then names a receipt at 40 on its own turn 23. A second such match 26 steps later gives a stride of 59 at 40 as well. The readings below were withheld. A period is the shortest repeat of the binary return pattern. Both round trips use turns at 19.

| Step | Center at 19 | Center at 40 | Periods at 19 and 40 | Round trips | Jobs at 8 | Jobs at 23 |
|---|---:|---:|---|---|---|---|
| 27 | 1,623 | 1,616 | 4, 4 | 7, 8 | 2, 1 | 1, 2 |
| 28 | 1,682 | 1,675 | 2, 2 | 8, 10 | 0, 2 | 0, 2 |
| 29 | 1,741 | 1,734 | 4, 4 | 7, 8 | 2, 1 | 1, 2 |

When the pace changes again the first centers are 42 and 35, the two strides are 83 and step 27 falls at 2,283 and 2,276. The periods, trips and jobs in the table all recur. The seven-turn difference between displayed centers in this example is a choice of corresponding records. It gives no one-way travel time.

## Find the windows on two clocks

* At 19, write one bit per turn indicating a receipt before the next turn. Use 900 bits after the first twelve turns. For lags one through sixteen count mismatches against the preceding bit at that lag, scoring positions 17 through 900. Choose the shortest lag with the fewest misses. It is four. Keep every mismatch position at that lag within the sample, including positions before 17.
* For each candidate integer spacing, reduce the mismatch positions modulo that spacing. Find the shortest arc containing all of them by removing the largest gap around the circle. Use the largest spacing attaining the smallest arc width. Search from four times the chosen lag to a third of the span of mismatch positions. A divisor can fit equally well. This estimator and the search range were chosen on pilots.
* Put the first center at 19 half a spacing, rounded down, before the first mismatch. Use the [carried credit](PEER.md) on the last receipt by this center to name a receipt at 40. That receipt anchors the first center there. Repeat the match at step 26. Divide the elapsed turns at 40 by 26 and round to the nearest integer for its own stride. The observer can shift either turn origin by a constant without changing these differences or matches.
* At steps 0, 2, …, 26 read eight turns per sponsor, from three before the center through four after. Require two identical four-bit blocks with two receipts each. Compare only whether the two periods differ. The [fourteen answers](README.md) identify the opening among 80 possibilities. Each known worker choice adds or subtracts its increment in the same finite table. Extrapolate the two local turn sequences independently. The reader repeats identification with all later records removed. Starting the 900-bit sample after eight or twenty turns gives the same centers and predictions.

This procedure presumes a start within the initial quiet stretch, the turn definition, a repeating drive with integer spacing and the known command order. It infers the sampling centers on this family of preparations. It does not infer a unique physical second or recognize an arbitrary fragment of an unknown drive.

## Which measurements are independent?

The calibration uses one window per opening at step 26 of the original sweep, ordinary receipt priority. Record the two periods, two round trips and job counts at each relay, indexed by the label reached at that step. Each label occurs once. No later reading enters this table.

**Reports.** Take the two receipts in four turns beginning at the center at 19. For each, find the first receipt at 40 carrying at least that credit, then the first at 19 carrying at least the returning credit from 40. Subtract the starting turn at 19 and sort the two durations. Eleven pairs occur in the table. The durations include waiting and any later credit that overtakes the first.

**Work.** Each sponsor sends one payment to its relay per turn. Match each payment to the group of receipts at 8 or 23 containing that payment. Starting from the center, count how many of the next four starts allow at least four issues in two groups. Also count how many allow two issues in the first group alone. These are actual issues in the relay's own book. Neither the relay counts nor later travel times are inputs to identification.

**An energy control.** Labels $(6,0)$ and $(7,1)$ give the same period four at 19, trips of five and seven, and jobs $(1,2)$ at each relay. At 40 their periods are four and two respectively. Each case occurs 146 times per new pace. Even adding the two trips and 19's period to these work counts cannot fix 40's frequency. The earlier fourteen comparisons preserve more information. No identification of this work with excitation energy follows.

## Experiment and controls

Keep the [80 openings](README.md) and first thirteen $(8,21)$ rounds. Run all 36 test commands in reverse list order and finish with one grant at 8. Each step still uses only local triggers. For spacing $m$ and operation $j$ the sponsor-counted threshold at 8 or 23 is $mj$. At the other workers use $\lfloor 3mj/4+(Mg)_u\rfloor$ with the [earlier grant correction](../EXTENSION.md). Each sponsor begins with $300m+3$ extra units for $100m$ working turns. Grants and command choices are laboratory inputs. The scorer knows the release length and settings. The pace estimator gets just the 900 bits.

The new panel covers both receipt priorities at each pace. Both native service traversals agree on every signed word, grant cut and registered sponsor report. The 73 steps after calibration give 11,680 comparisons per pace. They overlap in their preparations. Counts describe exact checks on this finite panel.

* Keep all early matches, then add one turn to 40's stride. At 59 the eight-bit period check fails in 1,328 windows and gives a valid but wrong period in 2,172 more. At 83 these counts are 1,122 and 1,186.
* Applying the same table to the original opening window **before any operation** fails at three labels, $(2,5),(0,8),(7,8)$. The period labels alone do not license the full prediction outside the tested preparation.

Run `python3 -IBS cadence.py` here. With the model environment, `python3 -IB vary.py` repeats the 320 registered releases in both traversals. The [earlier registrations](PEER.md) check the reports used in calibration.
