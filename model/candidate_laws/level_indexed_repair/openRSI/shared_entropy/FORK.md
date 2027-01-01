# Two entry routes and an extra reply from one deposit

**2a and 2b · OPH-15 and OW-26 calibration.** As 37 receives a payment from 60, can it predict whether 38 will receive one from 33 during this trip? On the selected launches below, a complete report of the four earlier doors at 0, 7, 33 and 65 and the entry branch still leaves 32 of 108 reports ambiguous. **Observer 37 can both recognize the sample and predict the answer from 99 previous receipt flags alone.** It keeps one bit per receipt, whether it came from 60. Even 98 flags can fail.

One initial deposit drives both branches around a loop on [level-indexed repair v0.1](../../SPEC.md). The final law has not been found. The observed frequencies select the maximum entropy distribution of the 108 reports on these launches. They also give a direct control on how much the next reply depends on information left out of those reports.

[Exact checker and acquisition](fork.py) · [Three native preparations](fork.json.gz) · [Four-home reference](README.md#what-the-observers-compare)

## The trial

Retain these Level 2 doors, routing all others to the collector X at 640. Each listed site has one resident. Only 53 has a label, plus, and 340,200 extra units, all present at opening. Run the ordinary service through settlement.

| Payer | Door 0 | Door 1 | Door 2 |
|---|---:|---:|---:|
| 53 | X | X | 58 |
| 58 | 53 | 63 | X |
| 63 | 58 | 60 | X |
| 60 | 37 | 63 | X |
| 37 | 2 | 38 | 60 |
| 2 | X | 7 | 37 |
| 38 | X | 37 | 33 |
| 0 | 33 | 7 | 65 |
| 7 | 2 | X | 0 |
| 33 | 96 | 38 | 0 |
| 65 | 0 | X | X |
| 96 | X | X | 33 |

Launch at a receipt from 60 at 37. Follow its payments until collection or payment back to 60. A second passage into the four homes during the same trip belongs to its continuation. Compare issues and receipts by sender, recipient and directed ordinal. Each observer orders its own entries on its receipt clock. Service order is used only to establish clearance.

**Select by earlier records.** Keep the launch when 2 last paid X, 38 last paid 37 and 96 last paid X. Either numbered collector door at 96 qualifies. Write $K=0$ or $1$ for that door. The branch $B$ is the first of the four homes entered. The report $S$ lists the last numbered issues at 0, 7, 33 and 65 just before launch. Withhold $K$. The outcome $Y$ is one if 38 receives a payment from 33 during this trip, zero otherwise. This includes a possible continuation after the first departure from the four homes.

The sample can be selected at 37 before any outcome. The shorter descriptions at other homes below use prefix comparisons at the same cuts assembled after delivery, with no assumption of simultaneous clocks.

## What the one release supplies

During a complete cycle of 2,071 launches there are 216 selected launches. On each line all 54 legal four-home reports occur exactly once.

| Branch $B$ | Previous collector door $K$ at 96 | Cases | 38 receives from 33 |
|---:|---:|---:|---:|
| 7 | 0 | 54 | 11 |
| 7 | 1 | 54 | 22 |
| 33 | 0 | 54 | 21 |
| 33 | 1 | 54 | 42 |

In particular $B$ and $S$ are independent at their measured frequencies, with joint entropy $\ln108$ nats. At each launch keep only the issues inside the four homes through their first outbound door. The numbered histogram is exactly twice the part of the 216-transition reference with buyers 7 and 33. The outlets now connect to actual workers or X. There is no claim of directly funding 0 or 65, or matching the original four-buyer tables.

For the [five-issue route](ADVANCE.md) $7,0,65,0,33$ the terminal doors split two and two. On the two exits through door 1, 38 always hears from 33. On the two through door 0 it hears from 33 only when $K=1$. The initial issue from 33 then went to 96 and came back before 33 paid 38.

For all 108 pairs $(S,B)$, the ordered pair of answers at $K=0,1$ is $(0,0)$ in 44 cases, $(0,1)$ in 32 and $(1,1)$ in 32. Hence the additional uncertainty of the reply given $(S,B)$ is exactly $(32/108)\ln 2$ nats. A reader forced to give one definite answer per pair must miss at least 32 of 216 trials. Giving $K$ eliminates that loss.

## Why the counts follow

An entry at 37 traverses at most 17 issues among the eight homes $0,7,33,65,2,38,37,96$, checked at all $3^8$ openings. The [four-station feeder calculation](../community/paired/feeder.py) applies to 60, 63, 58 and the funded tip 53. Each of the three nearest feeder stations receives at most two units per visit and clears them all. The check allows any sequence of zero or one payments from the tip per visit and either no return or a return through the inlet by half-service 23. It excludes a new launch during that interval while an earlier trip remains open. This uses only the bound on the trip and the single attachment at 37, so the internal loop is allowed. Repeated division by three along the four feeder stages guarantees at least 4,200 entries.

After clearance the last issues cannot contain an internal directed cycle. Following a payment on such a cycle would require a later issue at its recipient and eventually a later issue at the starting home. Enumerating lists without directed cycles gives 2,071. Represent a missing initial issue by the predecessor of the ready door for the finite enumeration. All starts reach this set within 17 launches. A return to the same doors after $m$ launches requires whole turns $t_u$ at every home. Thus $3t_u$ equals the sum of neighbouring internal turns plus $m$ at 37. In the listed eight-home order the unique solution is
$$
 t=\frac m{2071}(135,168,192,45,369,377,939,64).
$$
Uniqueness follows from the positive sum of squares of differences across internal contacts plus squares at exits. Since 64 is coprime to 2,071 the cycle contains every legal list exactly once. The checker also walks this cycle and verifies the counts. Every home issues within a cycle. The tested launches begin after 17 plus a complete cycle, so every earlier door is an actual report.

On a selected launch, 37 cannot last have paid 38 since 38 last paid 37. Its remaining previous doors 2 and 0 give the next routes $37,2,7$ and $37,38,33$ respectively. Neither produces an exterior cycle. The previous issues of 2 and 96 both point out to X, so no exterior edge points into the four homes. Every legal four-home list therefore extends for both choices at 37 and both choices at 96. The first departure is determined by $(S,B)$. The continuation is determined by the complete list. Tracing those routes gives the table.

## What each reader needs

* At 37 use the previous 99 receipt flags, excluding the launching receipt. They distinguish the three answers outside the selection, selected with $Y=0$, and selected with $Y=1$. If 37 retains sender names instead, 95 receipts identify the entire eight-home list, and 94 can still fail even for the three answers.
* At 33 mark its last five receipts for whether they came from 96. On selected launches $K=1$ exactly when none did. Four flags can agree at opposite values of $K$.
* Give 0 the pair $(S,B)$ on a selected launch. Its last 41 receipt flags marking payments from 33 determine $Y$. Even retaining sender names at 0 for 40 receipts can fail. Without the other reports two selected launches in one run can have identical complete local prefixes at 0 and opposite answers. The lists 20210120 and 21010121 in the eight-home order occur seven launches apart, with no intervening entry at 0.

The checker groups equal consecutive windows at all phases, checks the stated answers and exhibits ambiguity at each shorter length. No absolute position or known starting phase is supplied to these windows. The readings at 0 and 33 are retrospective comparisons. The test at 37 needs only its own book.

For seed 2026 at both inlet priorities the native books contain 7,480 launches apiece. Seed 1477 with reversed priority has 7,481. After the stated initial window the checker compares all remaining 5,392, 5,392 and 5,393 forecasts against the books, including the whole first measured cycle in each. Reversing independent service traversal preserves every book.

The positive entropy here counts measured frequencies at selected launches of one deterministic cycle. Repeated cycles have zero asymptotic entropy rate. No random source, law of weights for arbitrary orders, or conversion of receipts to proper time is implied.

Replay with `python3 -IBS fork.py`. Reacquire with `python3 -IB fork.py --acquire` in the reference environment.
