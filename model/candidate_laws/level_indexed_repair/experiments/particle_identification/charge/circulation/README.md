# Which reading crosses the bridge?

**Work moves on. A signed change stays at the first crossing.** On all 48 uninterrupted Level 202 flights, one station first gained the ability to pay a task without another grant. When the bridge could pay for free, that first station again needed a grant. Its choice of cheapest task still recorded the entire signed change inside the region. The landing station saved one grant for every source and both signs.

This experiment concerns observer measurements and their shared payment order (2a, 2b). The three source readings use a [previously calibrated conserved sum modulo three](../README.md). The signs have a conventional orientation. Identifying them with electric charge would require another physical comparison.

## Read the direction of flow from work alone

At each checkpoint use disposable copies. Let one lane pay while its recipients wait. At a refusal supply one grant and retry. The price $P_{uv}$ is the cumulative grants needed at $u$ to reach its next payment to $v$, including any earlier payments to other neighbours. On a fresh copy reverse the lanes. Three successful tasks per payer give three prices. With $s=0,1,2$ units initially present they are $2-s,3-s,4-s$ in order. This follows from the one-unit reserve and the advance of one door after each issue. The minimum gives the holding and its target gives the ready door. The challenges never feed the science run.

**A counting identity.** At a payer $u$ with three working doors, let $N_v$ count intervening issues to $v$. Compare two such panels. Then

$$
\Delta(P_{uv}-P_{uw})=3(N_v-N_w).
$$

The common funding term cancels. A payment rotates the used door's rank from 0 to 2 and reduces each other rank by one. The difference therefore gains three, loses three or stays fixed. Receipts and grants leave the ranks alone. Sum over payments, with only the endpoint holdings restricted as above. With the payer's own total debit increment the three counts are unique, since their differences determine them up to adding the same integer to all three. [The reader](check.py) checks this reconstruction against the bilateral tickets at every cut.

For any oriented simple circuit sum **next price minus previous price** over its stations, divide by three and take the change since launch. This gives the number of forward payments along the circuit minus the number backward. A payment to a third neighbour contributes zero. The result counts oriented edges, with no assumption that the flight completed a lap. It does not recover chronology or identify an individual carrier.

The [Lean proof](Circulation.lean) checks the first target, the grant threshold, the price difference identity and the sum along an arbitrary walk. It gives a shorter reconstruction when the two holdings are already known. For a given target, three times its count equals the total debit increment plus its price change plus the change in holdings. In the experiments each holding is two minus the minimum price. Check with the repository toolchain by running `lean` on this file from the Lean project.

At larger holdings the first three tasks may all be free. [Continue through the first funded turn](repetition/README.md) to recover the counts from incoming credits and task prices at arbitrary finite holdings.

## Two independent crossings

Use either order of the [two six-station circuits A and B](PLAN.md). Index them from zero in the listed orientations. The flight enters the first at 0, takes side 1 or 5, and leaves from 3 for bridge 32674307. It enters the second at 3 and leaves from 0. Two earlier grants steer the two forks independently. Each either fills a vacancy directly or lets the fork pay it. One further grant at a choice of three donors starts the unmarked flight. All 14 payments then occur by ordinary service. The prepared guides, occupied stations and receiving priority are laboratory inputs. Checkpoints name paired receipts on this path, with no shared elapsed time assumed.

Take first sites 1 through 5, the bridge and second sites 2 through 4 as region $D$. Let $x,y$ be the respective weights at the chosen sites 1 or 5, each $+1$ or $-1$. At each station the three prices give $s$ and the ready door $h$ for the calibrated reading $q_u s+b_u(h)$. When $u$ pays $v$, its door offset changes by $q_u-q_v$. Thus $u$ loses $q_v$ and $v$ gains $q_v$. A payment inside $D$ cancels exactly. The table gives changes from the matched opening. Only the last column uses arithmetic modulo three.

| Checkpoint | First circuit | Second circuit | Sum inside $D$ |
| --- | ---: | ---: | ---: |
| First signed receipt, 6 | $x$ | 0 | $x$ |
| Bridge receives, 9 | $3x$ | 0 | $x$ |
| Last interior receipt, 11 | $3x$ | $-y$ | $x$ |
| Second signed receipt, 12 | $3x$ | $-2y$ | $x-y$ |
| Catcher receives, 14 | $3x$ | $-3y$ | $x-y$ |

On receipt 6 the contribution $x$ is in the holding. At 9 and 11 it is entirely in the changed door at **that same station**, while the free task is at the bridge and then at the second interior payer. From 12 onward that latter payer contributes $-y$. Even when $x=y$ the zero sum hides two individually readable changes. All twelve combinations of source, $x$ and $y$ occur in each direction under each of two priorities. The independent 85-station assay after capture always gives the donor increment relative to its own blank.

## Two ways to imitate the result

* **Interrupt the bridge.** Omit its opening resident. The flight stops on the bridge's first credit. After clearance spend the saved unit at its intended payee. There is no tenth ticket. In all 48 comparisons the two circuits reproduce all 36 prices at all six checkpoints, including the opening. The bridge itself now needs one more grant for each task when the first flight stops. The next fork issues at credit 0 instead of 1. The circulation and regional sum alone cannot certify a through flight.
* **Preset the doors.** Fill both vacancies directly and preset each chosen fork to the door it would have reached by paying. The 48 matches include 12 unchanged controls. All 42 prices, all flight tickets and all final assay books agree. A fork which actually paid its pilot records its first receipt at journal entry 2, versus 1 on the preset, both at credit 1. Its pilot payee makes the opening challenges at credit 1 versus 0.

Four of the sixteen prelaunch blank assays also differ in order. With only the second pilot paid, 32676880 first receives from 32676977. With the preset it first pays 32674313. [Clearance](../../../../service.c#L80) retains which lane is next when [new grants arrive](../../../../continuation.py#L111). The single even-lane pilot changes that order. Every station's sequence of issues and count of each letter agree. The calibrated reading survives this distinction.

## Can the receiver name the donor?

A further comparison after the experiment used **all seven fields** of each challenge, aligned by payer and payee. Only two vary with the donor at fixed settings. Subtract the payee's opening credit from its credit on the same challenge.

| Entrance | First probe | Second probe |
| --- | --- | --- |
| A | 33360896 → 33363969 | 33360898 → 33360921 |
| B | 32676866 → 32670725 | 32676894 → 32676891 |

The pairs are $(0,0),(0,1),(1,0)$ for donors $0,+1,-1$ respectively on all 720 post-launch panels across the three archives. Each probe obtains a positive receipt even for zero change. Both are needed among these individual fields. Both **reach back into the launch leads**. Every far-circuit and catcher field agrees.

There is also a finite limit on a downstream test. Exclude the first five paying sites of each of the three possible routes, a union of 12 sites for A or 11 for B. At fixed setup the same fifth ticket enters the first circuit. By then each visited lead payer has spent its extra unit. All differences in earlier journals and ready doors are confined to the excluded set. Outside it the opening, service order and every receipt agree. Under [ordinary service](../../../../service.c#L80) the next exterior issues and ordered receipts therefore agree if boundary inputs, including their timing and any labels, agree. Induct for any finite common continuation, including choices based on those exterior journals with shared randomness. Without access to the excluded records or a differing return from them, the best success probability for a uniform donor is $1/3$. A query paid downstream can still reach upstream. The two probes show why the boundary condition matters.

A [later inquiry paid entirely at the catcher](late/README.md) breaks this isolation. Observer 32674305 names the donor on its 22nd credit even when that donor was chosen only after capture.

## Replay

Run `python3 -IBS check.py` for the independent reader. Run `python3 -IB trial.py` with NumPy and a C compiler for native acquisitions at collar widths five and eight. The two widths give identical archived observations on each prepared Level 202 patch. Each archive contains 16 opening panels and 240 later panels. The 48 settings exhaust this finite menu. They are not independent random draws.

[Through](books.json.gz) · [Interrupted](split.json.gz) · [Preset](preset.json.gz) · [Acquisition](trial.py) · [Plan and order of controls](PLAN.md)
