# Can the same observer lose and recover the shared reading? · OW-01 and OW-12

**Yes.** On one Level 202 optical opening, O at 32670725 can recover the three-valued reading of L, U and V. Letting N pay erases every distinction O’s full book has in common with the earlier integer. Open Z as well and change the end that asks the questions. O recovers all three answers again. The result shows which measurements retain a common distinction. Identifying it with electric charge remains open.

[Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=remote-listener) · [Predictions](REMOTE_PLAN.md) · [Line and branch records](remote.json.gz) · [Seven-worker records](restore.json.gz) · [Verifier](remote.py) · [Lean proof](Remote.lean)

## 2a · One receiver, four settings

Start after the [optical release from 1940](README.md#2a--who-hears-what) reaches X. Compare copies with hidden additional grants at X, D and B. The [earlier integer detector](../README.md) reads $s=3x+d$, where lower-case letters count grants. The [three listeners](README.md) recover $-s$ modulo three from their circular patterns. Can O alone predict the same answer?

O hears receipts from R. Its neighbour 32670726 sends one closing ticket for setup and one after each inquiry. For each question give the indicated worker one grant and let the workers clear before the next closure. Keep every local payment, including those before the repeating sequence. The funding list and the total are hidden unless explicitly supplied. Compare matched preparations by batch and by local question number.

| Who can pay | Who receives each inquiry | Repeating hits | Maximum number of answers common to O and $s$ |
|---|---|---:|---:|
| T, B, D, X, R | T | 1 in 144 | **3** |
| Add N | T | 3 in 368 | **1** |
| Add N and Z to the original five | T | 1 in 120 | **1** |
| Same seven | R | 46 in 120 | **3** |

“One” means only constant answers. O still distinguishes many preparations. A common answer must be computable independently from O’s own receipts and from $s$ for every nonnegative batch. It may be nonlinear.

## 2b · Why the sixth worker matters

Use [the optical team’s two probes](../../../../../../../experiments/particle_identification/photon/charged_target/converted_pair/B_PROBE.md) with a grant to each worker at setup. Measure against the undosed optical catch. With five workers the shift after 21 questions is $21x+8d+3b$ modulo 144. Reducing that shift modulo three gives precisely $-s$ modulo three. The prior finite check covers every opening door and each further grant. The new test uses the actual catch with and without an extra 21 grants at T before questioning.

Two exact ties in O’s **complete** record supply the converse. Each uses a grant already present in the common priming. B and D already held one unit before priming. A full turn pays each neighbour once and restores the payer’s door. Exterior recipients stay held.

* **Eight B versus three D, on both settings.** Include the priming B. Nine extra units at B allow three full turns, sending three units each to T, D and the exterior. T makes one turn, returning one to B. This leaves precisely the priming B and three D among the workers.
* **Three X plus three B versus eight D, with N working.** Include the priming D. Three full turns at D send three units each to X, B and N. N has its holding from priming and can make one turn, returning one unit to D. This leaves the priming D and three each at X and B.

None of these initial turns pays O. All affected worker doors return to their opening. The same additional grants may be present on both arms. [Legal clearance](../README.md#why-this-covers-arbitrarily-large-batches) fixes remaining doors and exterior totals. Before the setup closure O can hear only R, so equal totals also give identical ordered receipts there. The subsequent inquiries start in identical worker conditions.

The first tie forces any shared function $f$ to obey $f(k+3)=f(k)$ at every score $k$. With five workers the measured shift attains this bound. With six the second tie also forces $f(k+9)=f(k+8)$. Period three then identifies every pair of neighbouring values. No recalibration of O’s own history can restore the lost distinction.

## What if O knows the cost?

The smallest equal-budget example is **15X + 31B versus 46D**. The earlier integer reads **45 versus 46**. O records identical books when N works, even with the extra T preparation. Holding N resolves the difference.

To see minimality, a matched 368-slot word after the first 21 inquiries fixes all six ready doors at that point. The [cycle check](../../../../../../../experiments/particle_identification/photon/charged_target/converted_pair/b_probe_read.py) reaches one cycle with a distinct shift for each position. Holdings have returned to one. Differences of issue counts from the same opening must therefore be full turns. Matching setup and the first 21 slots fixes the number of payments from R to O, so the difference in R turns is zero.

Balance at the six workers gives the following possible differences, in order X, D, B, for integers $i,j$.

$$ (\Delta x,\Delta d,\Delta b)=(3i,-8i-3j,3i+8j). $$

The [turn equations](Remote.lean) imply $55\Delta x+24\Delta d+9\Delta b=0$. Checking both arms up to eight grants gives only the two basic ties above and their reversals after common grants are removed. At equal cost every nonzero difference is a multiple of $(15,-46,31)$. The recorded example attains the bound. Its working doors and O’s setup hits match immediately, so adding the same D grants preserves the tie. Thus if O also knows total cost, all scores below 45 can be recovered individually. Scores from 45 upwards must share one answer. This gives **46 common answers** when the other detector reports only $s$.

## Moving the question to the other end

With seven workers use exactly [L, U and V’s opening](README.md), filling N and Z and giving D three priming grants. Hold that setup fixed across the two inquiry routes. Three D and eight B give identical setup hits and identical next doors on every one of the 960 positions. This again caps agreement with $s$ at three answers.

When T asks, **X + 2D** and **2X + B** give identical O books even though the earlier scores are 5 and 6. The verifier checks the same tie with zero through fourteen D grants added to both. Every fifteen D grants restore all seven doors and add one setup hit at O. This extends the tie to every common D addition, forcing the same collapse as above.

When R asks, O can recover the three listeners’ **15 dated positions**. For each of the 960 reachable positions the verifier associates O’s own first 119 answers with the position found independently by the three listeners. Each of the 540 different prefixes gives one unambiguous position. Reducing modulo three recovers the shared answer with the sign convention above. The earlier matched 46-grant preparations now differ.

**Question 119 is necessary.** Give D + 5B or 2D + 2B. Setup and the first 118 answers at O agree. O then hears hit-gap or gap-hit respectively. The positions are 1 and 14. The comparison uses the measured paid route, with no supplied field or conversion to proper time. To apply it to electric charge, [test the physical exposure](ELECTRIC.md) independently across routes.

## Reproduce

Run `python3 -IBS remote.py` here. It replays the O books, the earlier two settings of the integer detector and the finite comparisons. For new acquisitions with simulator dependencies, run `python3 -IB remote_acquire.py` and `python3 -IB restore_acquire.py`. Both check optical circulations of either sign on physical collars 3 and 4 against the archives. From the repository’s Lean directory run `lake env lean` on the absolute path to `Remote.lean`.
