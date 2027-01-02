# A phase reading at 38 and a clock test across nine schedules

**2a and 2b · Level-indexed repair v0.1, bounded Level 202, seed 1486.** With 23 registered, observer 38 can predict a later phase reading by 10 **even when 8 makes no probing purchase**. With 21 registered instead, 38 keeps an identical journal over 272 active trials. Under constant delivery on two links, transferring interval ratios from that identical journal requires a longest turn at 40 more than **1.12 times** its shortest in at least one trial. The two registrations are separate experiments.

[Phase replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=phase-at-38) · [Timing replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=nine-schedules) · [Checks](phase_clock.py) · [New records](phase_clock.json.gz) · [Earlier records](neighbour.json.gz) · [Preparation](QUESTION.md)

## Which reading comes first?

Take the two routes and commands in the preparation. Let $a=1$ for routing the unit via 3 and $c=1$ for switch. Workers 10 and 3 make purchases on thresholds $30+3s$ and $66+3s$ on their own receipts. Relay 8 waits 68 or 69 receipts after its local trigger. Controls use 59 or omit this purchase. Observer 38 receives no grant. No shift, route or command is supplied to its reader.

With 23 registered, write $r_j$ for the latest count 38 hears from 23 on receipt $j$. On every third receipt test $r_j>2j$. At the first success, $m$, wait two more receipts. Then

$$
x=2m+5-r_{m+2}=a\mathbin{\mathrm{XOR}}c.
$$

The payment words and reports at 38 agree through $m+1$ at fixed shift and priority. On the next receipt, $x$ is the phase bit alone. For example, after 61 on receipt 30, 38 sees 65 or 64 on receipt 32. Each value still allows two preparations.

| Reading in the same trial, at shift zero | 65 | 64 |
|---|---:|---:|
| 10's last completed gap at receipt 33 | 1 | 2 |
| 10's last four gaps at receipt 54, each | 1 | 3 |
| 19's gap in turns ending on receipt 44, wait 68 | 1 | 2 |
| Same gap with wait 69 or either control | 2 | 2 |

At 10 count own receipts between paying 23 and paying 3. At 19 count triples of issues between returns. Add $3s$ to the receipt numbers at 10 and $2s$ to those at 19, using $s=(m-30)/3$. The prediction via the temporary gap $g$ at 10 gives the same later gap $2g-1$ as the direct prediction $1+2x$ from 38. These are exact comparisons of matched trials. The agreement also holds for any common weighting of the tested trials.

Follow each local order and match every payment by sender, recipient and ordinal. The reading at 38 can first enter 10's past on receipt $m+5$ or $m+6$, and 19's on receipt $22+2s$. This puts it before both later tests. The sampling events at 38 and at 10's $m+3$ are unordered relative to each other. The earlier issue completing 10's temporary gap **can** already be in 38's past. This is a causal check, without a claim of independent sources, a transmitted forecast or quantum interference.

## The control that changes the forecast

For either active wait the report on receipt $m+41$ is $2m+82-a$. Thus 38 learns the route and can combine it with the phase bit to recover the command. The complete journal at 38 agrees between the two waits. On the same signed books the return at 19 can change. The probe setting matters for predicting 19's reading.

With no purchase, 38 sees the same reports as with an active wait through $m+40$. The next report is $2m+83$ for both routes. This is the very receipt at which 23's fourth [forecast count](NEIGHBOUR.md#a-forecast-on-38s-clock) changes from $92+4s$ to $93+4s$. With wait 59 the first report difference occurs at $m+35$, and the second forecast count changes from $86+4s$ to $85+4s$. **At $m$ the original five-count prediction requires the active preparation.** The phase prediction survives both controls.

## How much freedom does a different turn rate buy?

Now register **21** with 38. Repeating each active preparation preserves all eight payment words, and 38 has one complete journal across the entire panel under this registration. No one reader uses both registrations at once.

Take the nine even shifts from 0 through 16. Number the selected entries in 38's book as follows.

| Index | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Entry at 38 | 129 | 141 | 153 | 165 | 177 | 189 | 201 | 213 | 225 | 233 |
| Count at 23, shift 0 | 86 | 92 | 100 | 108 | 116 | 124 | 132 | 140 | 148 | 154 |
| Count at 23, shift 16 | 86 | 94 | 102 | 110 | 118 | 126 | 134 | 142 | 150 | 154 |

At each selected receipt from 23, count how many working payments from 40 had reached 23 before the corresponding issue. The first count is 86 on every shift. The nine successive differences are 8 for the first eight gaps and 6 for the last, **subtracting two from gap $i$ on shift $2i$**, starting at gap zero. The pattern recurs at both priorities, both active waits, both routes and both commands.

Assume each link 40→23 and 23→38 has a constant total delay within a trial. At 23 allow any wait before issue consistent with its order. If a count is $k$, 38's date lies strictly between 40's working issues $k$ and $k+1$ translated by the sum of the delays. Each trial can have its own origins, scales, delays and arbitrary turn lengths. Write $R$ for an upper bound on the longest divided by shortest turn at 40 within each trial. Use the shortest as that trial's unit.

Ask whether the intervals at 38 can have the same proportions on these identical journals. No equal cycles at 38 are assumed. For gap $i$ use the copy on which its count difference is reduced. The gap then lasts less than $7R$ for the first eight and less than $5R$ for the last. The two parts of the full interval divided at entry 189 must add to one.

* For gaps 0 through 4, the remaining tails after the gap last more than $61,53,45,37,29$ respectively. For example $154-92-1=61$. A tail of length greater than $k$ after a gap shorter than $7R$ retains more than $k/(k+7R)$ of the interval starting at that gap. Multiply these five factors. This bounds the fraction **after** 189 from below.
* For gaps 8 through 5 work backwards. The preceding spans exceed $63,55,47,39$ respectively. Multiply $63/(63+5R)$ by the three corresponding factors with $7R$. This bounds the fraction **before** 189 from below.

The products telescope because the fractions at 38 transfer. At $R=1.12$ the lower bounds are approximately 0.427012 and 0.573576, adding to more than one in exact arithmetic. Smaller $R$ only increases them. The [two-copy test](NEIGHBOUR.md#the-same-history-can-require-two-different-ratios) had zero margin. Nine schedules give a positive margin even with independent turn tables.

### If the same turn table and scale must also transfer

On this **stronger assumption** allow a separate combined offset for each shift. At entries 141, 153, …, 225 the count increases by two between consecutive even shifts, in turn. To keep a single set of dates at 38, the offset must fall by more than a shortest turn each time. Yet at entry 3 all counts equal two. All offsets must fit within the duration between working issues 2 and 3. Hence $R>8$.

The infimum eight is sharp for this two-link comparison. For any integer $n\ge1$ set the durations from ticket $k$ to the next, by $k\bmod4$, to $(8n+17,n,8n+17,6n+12)$. Write $T(k)$ for the issue dates and take positive offsets $C_s=8n+17-n\lfloor s/2\rfloor-s$. For each of the 80 receipts from 23 take the midpoint of the intersection over all 17 shifts of the windows

$$
(T(k_s)+C_s,\ T(k_s+1)+C_s).
$$

The checker verifies every upper endpoint minus every lower endpoint. Each is affine in $n$, with value at least one at $n=1$ and nonnegative slope. The counts strictly increase, so the midpoints do too. The ratio tends to eight. This construction covers the selected links. Extension to other links and a physical reason to select a clock remain open.

## Evidence and limits

Run `python3 -IBS phase_clock.py` here. With simulator dependencies `python3 -IB phase_clock.py --native` repeats the three registrations and both traversals. There are 544 settings, 272 active and 272 controls. The 336 additional records cover all controls and the four previously missing shifts 3, 8, 12 and 16. The two report formulas and the three-shift count comparison were forecast before these acquisitions. The temporary gap test, nine-schedule bound and sharp construction are retrospective. For shift 16 the original fifth target at entry 245 lies beyond the book. The comparison stops at the fourth target there. Reusing a periodic opening gives related schedules, with no estimate of generality across independent spheres.

The timing bounds apply to comparable dates with the specified transfer and delivery assumptions. A changed registration, different information, a nonlinear frame conversion, or a changing delay can alter the conclusion. The records give no independent proper duration, separation of handling from propagation, or excitation energy.
