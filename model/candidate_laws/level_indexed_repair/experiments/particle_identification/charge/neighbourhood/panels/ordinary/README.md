# Two disjoint groups predict every local receipt count

**On the default Level 2 sphere, observer 0 receives one credit from a release at home, two from a release at register 639 and five when both release together.** Two groups, each reading only its own new journals, independently predict all three answers. Register 623 receives zero, zero and three. The prediction works across the whole sphere. [Plan](PLAN.md) · [Local reports and held-out comparisons](spheres.json.gz) · [Independent reader](check.py)

Level-indexed repair v0.1. The final law remains open. Between settlements we supply ordinary grants. The law decides each payment. This removes the [earlier device's individual permissions](../README.md). It still takes a supplied chart, a known funding programme, separate reports at clearance and the pooling of many journals. A credit counts an actual receipt. These experiments establish no conversion to proper time.

A [repeatable reference](REFERENCE.md) then lets two individual observers count the copies in an unknown batch despite one extra grant anywhere. Two extra grants can fool both observers even if they compare their entire journals.

## 2b · A survey that either lane can read

Divide the working registers into the two lanes. Give the readers the three ordered contacts at each station. Suppose every working station holds one unit, has at least two working neighbours and can reach a collector. Only the resident condition needs preparation. Once a site holds one it cannot spend its last unit. All measured whole openings already meet this condition.

Take lane X to supply the signals and lane Y to listen. Split X into classes so every listener has neighbours in at least two classes. This takes at most four classes. Visit senders in address order. When assigning a class would make the last unassigned neighbour complete a uniform set at a listener, forbid that class. At most three listeners constrain each sender.

For each class in turn give its members one grant each and the rest of X three each. Wait for free settlement. The following comparison explains the [decoder](infer.py).

1. A three-grant site pays every door once on its first visit. A one-grant site pays exactly its ready door. If service first visits Y, that visit is silent.
2. Every listener receives at least one of the guaranteed payments. It therefore pays on its first opportunity after the receipts. **Its own first debit separates the first payers from every later return.** The listener needs only the list of payers before that debit. No clock alignment between listeners enters.
3. For each single-grant sender, the group can now name its first door. If nobody in Y received from it, it used its unique collecting door. Every site in Y also knows its own first paid door.
4. To compare doors observed in different waves, count how many times each turned. At settlement a station's issue count equals its grants plus its receipts. Y knows every working payment to X from its own issues, including the direction. Each listener counts its own turns directly. Thus Y can move every reading back to the beginning of the survey or forward to its end, modulo three.

Exchange the roles on the same continuing run. Both groups recover the same two lists of doors. Only the reports from one lane enter either reconstruction. On all eight preparations three classes per lane suffice, costing seven grants per station over six waves. Each report gives the first issued door, the number of issues, the sides from which payments arrived before that first issue, and total receipts on each side.

**Prediction.** Given any further finite batch of grants fixed before service, either group can forecast the number of payments through every directed door and hence all local credit increments. Starting from the reconstructed ready doors, forward the extra grants by any legal queue. The [count argument](../README.md#from-arbitrary-settled-readings-to-a-group) gives the same totals as ordinary service. The independent solver processes batches without reconstructing the order of native half-services. The result concerns the counts. It does not specify which page survives, the order of all arrivals or the identity of an individual unit.

## 2a and 2b · Withheld releases

We repeat each challenge from the same surveyed clearance on separate continuations. Release one at 0, one at the last working register, both together, or one at every working register. The first four numerical columns show **observer 0's new credits**. The fifth counts registers where the joint response differs from the sum of the singles. The last counts wrong predictions for the fourth challenge when one uses the doors **before** the survey.

| Sphere and opening | 0 | Last | Both | Everywhere | Fail addition | Stale doors |
|---|---:|---:|---:|---:|---:|---:|
| 0 default | 1 | 1 | 1 | 37 | 13 | 32 |
| 0 varied | 0 | 0 | 1 | 30 | 20 | 35 |
| 1 default | 4 | 0 | 4 | 195 | 125 | 144 |
| 1 varied | 2 | 0 | 2 | 190 | 51 | 138 |
| 2 default | 1 | 2 | 5 | 839 | 493 | 554 |
| 2 varied | 9 | 3 | 9 | 837 | 612 | 581 |
| 3 default | 3 | 0 | 3 | 553 | 0 | 2,246 |
| 3 varied | 4 | 0 | 4 | 554 | 0 | 2,202 |

Both groups correctly predicted **27,072 station counts covering 4,455,761 receipts** in the 32 tests, including zeros. The counts within one release are correlated. The survey changes the responses. Reusing the earlier doors misses 5,932 of 6,768 readings in the everywhere challenge.

In the Level 2 default run the singles shared 20 payers. The joint release reached **313** stations silent in both singles. Register 623 lay eight working contacts from the nearest payer in the union of the two single runs. We chose this illustration after looking at the results. Those contacts measure a route on the supplied graph. The experiments identify an interaction of the payment records without requiring a force or a distance in space.

### When do the clocks add?

After the four challenges we tested all 703 unordered pairs of different working sources on each Level 0 opening. On the default opening 71 pairs add at every clock and 632 fail. On the varied opening 331 add and 372 fail. In these two surveys the failing pairs were precisely the ones with a common payer. [All singles and pairs](pairs.json.gz) · [Reader](pairs.py)

For a general test on a fully occupied clearance, sum the two single issue counts at each station and call the result $n_u$. Route $n_u$ payments through one cyclic list starting at the measured door. Receipt counts add everywhere exactly when both checks pass.

- Each $n_u$ equals that station's joint grant plus the resulting incoming count.
- Among stations with $n_u>0$, the final proposed exits contain no directed cycle.

Indeed additive credits require exactly those issue counts by stock balance. A legal last payment to another working station must precede that station's last payment, since it must spend the arrival. Conversely a legal service cannot first exceed a balanced proposal. At that first excess the payer would have issued its full proposed count and received at most its proposed arrivals, leaving just the resident. If any proposed payments remain after settlement, the remainder balances at every station and none reaches a collector. Following the final proposed exits of those stations gives a cycle. This is the finite sink version of the [Friedrich–Levine odometer test](https://arxiv.org/abs/1006.1003).

**A designed control.** The two surveyed openings already separate all failing pairs by balance. We searched for a preparation that makes the second check matter. On an additional full Level 0 opening, grants at 21 and 32 produce 49 and 5 issues separately. Their sum balances. It would have 21 finish by paying 32 and 32 finish by paying 21. Jointly the [native run](cycle.json.gz) makes **52** issues, omitting precisely those two. The initial directions are specified in [the acquisition](collect.py).

## 2a · Recovering the Level 202 sign under ordinary service

Use the [36 signed stations A and 49 neighbours B](../README.md). Give one grant to each to fill any vacancies. This leaves the total ternary reading unchanged since the signs balance. Then A signals in three waves and B in two. Each listener has neighbours of at least two classes, and each sender has at most one door outside the audience. The class lists are supplied. Each station in A receives seven grants across its block. Each in B receives four. The full cost is $85+36\cdot7+49\cdot4=533$ grants. Each block has zero net signed input. Each group uses only the waves where it listens.

The hidden door of a B sender sometimes points to a working station outside the roster. A can still recover the table value at the start of the block. The change up to that sender's test wave is

$$\Delta b_u=q_u\big(g_u+\text{receipts at }u\big)-\sum_v q_v N_{u\to v}.$$

Here $g_u$ counts earlier grants in the block and $N$ counts payments. Every signed recipient is in A. When B listens, all working inputs to the hidden A stations come from B. When A listens, a hidden B station has $q_u=0$, so unknown outside receipts drop out. Subtract the change from the newly read table value. Listeners use their own first issue for their contribution. The settled stock terms sum to zero. This argument needs no claim that A can see every turn of B.

The two groups agree on all **117** settings. All 69 earlier settings match the independently acquired mounted comparison, including the six corner preparations. On twelve additional backgrounds the blank and the positive, negative and opposite grants have the predicted differences. The totals 0, 1, 2 occur 37, 41, 39 times. Omitting the change between waves gives 74 errors for A and 78 for B. These are counts on the specified roster. No physical electric charge or particle identity follows. [Separate reports](patch.json.gz)

## Reproduce

Run `python3 -IBS check.py` and `python3 -IBS pairs.py`. With NumPy and a C compiler, `python3 -IB collect.py` repeats the acquisitions and compares the archives. The default complete histories match the [release register](../../../../../../fixtures/release.json) for Levels 0–3. The second opening uses seed 10802 plus the level, positive stocks one to seven on working sites and newly drawn doors. Both native traversal orders give the same reports. Within each surveyed roster we check every working contact count against the recipient. The Level 202 preparations are localized on the complete sphere, with all other working stations initially vacant. The reader needs no boundary beyond the roster. The acquisition checks all exits with collars of 22 and 27 contacts at both incoming priorities. The [plan](PLAN.md) separates the exploratory comparisons from the forecasts.
