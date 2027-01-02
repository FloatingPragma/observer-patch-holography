# One later payment makes the phase readable at 19

**2a and 2b · Level-indexed repair v0.1, bounded Level 202, seed 1486.** Observer 10 can change the relative timing of two payment trains with help from neighbours who never look up the initial route. Observer 19 keeps exactly the same journal through 200 turns for all four preparations. Give relay 8 one further unit at the specified receipt. Now the change between two consecutive reports at 19 tells which phase 10 measured. Moving that purchase by a single receipt spoils the prediction on one preparation.

[Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=six-units) · [Six-unit trials](six.json.gz) · [Checks](six.py) · [Three registrations](selector.json.gz) · [Translation and controls](selector.py) · [Opening](QUESTION.md)

## What the observers do

Use the opening 01100010 in order 19, 8, 21, 38, 23, 10, 3, 40. Start each with one unit except 10, initially empty. Route one unit to 10 directly or via 3. Count the payment from 3 as a receipt at 10. Give 19 another 600 units. After its first three issues give 40 another 600. Each sponsor counts one turn per three of its own issues. Every worker counts its own receipts.

Each participant makes the indicated purchase once, at the end of the first intake reaching the threshold. A zero means no purchase. The experimenter supplies the opening, funds, thresholds and common instruction.

| At observer | 8 | 21 | 38 | 23 | 10 | 3 |
|---|---:|---:|---:|---:|---:|---:|
| Threshold in receipts | 60 | 30 | 30 | 60 | 30 | 30 |
| Hold | 1 | 1 | 1 | 1 | 1 | 1 |
| Switch | 0 | 3 | 1 | 0 | 0 | 2 |

At 10 count receipts from paying 23 to paying 3. At receipt 18 the last four completed gaps are all one for the direct route and three for the other. At receipt 54 check again. Both trains still have period three in the four measured intervals. The gap is one for a shift by a third of a cycle and three for alignment. Each of the two working directions gets exactly one payment in three consecutive issues. This share also follows from cycling through the three doors. The observation is which gap accompanies it.

## A second reading on the same trial

Observer 19 registers 40. Each return carries the latest count known from 40. Find the first pair of returns one turn apart. The second is receipt $j$, here 21. With no further purchase **even the full journal at 19 is identical** for both commands on both routes. It includes grants, payments, local dates and reports.

Let 8 buy one more unit on the intake reaching receipt 114. Read 40's counts at $j+20$ and $j+21$. The table gives the measurements at shift zero.

| Route | Instruction | Gap at 10 | Reports at 19 | Turns at 19 | Further issues before refusal at first return |
|---|---|---:|---|---|---:|
| Direct | Hold | 1 | 40 → 41 | 80 → 82 | 401 |
| Direct | Switch | 3 | 40 → 40 | 81 → 82 | 398 |
| Via 3 | Hold | 3 | 40 → 40 | 80 → 82 | 401 |
| Via 3 | Switch | 1 | 39 → 40 | 80 → 82 | 401 |

**Predict the increase by subtracting 10's gap from three and dividing by two.** One means the gap was one. Zero means it was three. Neither the route nor the command enters this calculation. The complete books at 19 agree through $j+19$ with the probe. The next two returns together distinguish all four preparations. Only the increase by itself reads just the phase.

To check the order, match each payment by sender, receiver and ordinal. Follow the local orders and those matches forward from 10's reading. Its earliest possible influence reaches 19 on receipt $j+16$ and reaches 8 before the extra purchase. There is no use of a shared time origin. This order allows ordinary communication.

**Control.** Change only the extra threshold to 115. Direct hold now gives 40 → 40. The other three increases are unchanged. On copies stopped after each return, let only 19 issue until the first refusal. The limits agree between the two thresholds in every preparation. All four give 396 issues after the second return. These are actual purchases. The first limit follows from $600+k-3t$ on receipt $k$ in turn $t$, since one unit must remain. These readings give work in payment units. An independent energy calibration is open. [Tracing the payments](LAST_ISSUE.md) shows why the report missed the phase and how the observers recover it from the issues at 40.

## What is hidden depends on the instrument

Register 8 with 19 on copies **without** the extra purchase. The signed payments at all eight observers stay fixed on matched copies. At receipt 20, 19 hears 61 for hold and 62 for switch. At 23 it hears 68 for either hold, 69 for direct switch and 70 for switch via 3. There are three complete journals. The earlier equality with 40 registered is specific to that instrument.

The six-unit operation removes the earlier [lookup of a gap](SWITCH.md#how-the-two-neighbours-decide) for exchanging the phase. It has a different distribution of costs among the workers. Simply fixing the original two buyers' prices at 1 and 3, then 3 and 1, also exchanges the gap and restores it without a probe. But on the route via 3, observer 19 already sees a one-turn gap at $j+3$ instead of two. This control would fail a test of equality of the whole journal.

## A nonconstant first reading

In a separate test keep the [original two buyers](QUESTION.md) and wait 69 at 8. This preparation **does** use their earlier gaps. Change only which report 19 retains on matched copies. A registration is a choice of monitoring apparatus before the trial. It leaves every payment and purchase fixed. A report can travel via intermediaries.

[Replay the three instruments](https://ldc.floatingpragma.ai/?view=openwave&experiment=three-registers)

Write $a=1$ for the route via 3, $c=1$ for switch and $x=a\mathbin{\mathrm{XOR}}c$ for the phase bit. The gap at 10 is $1+2x$ after the first purchases. Here are the readings with $j=21$.

| Registration at 19 | Readings | What the whole journal distinguishes |
|---|---|---|
| 40 | $48-a$ on receipt 49 | Only route |
| 8 | $134-x$ on receipt 44 | Only phase |
| 10 | $3(1-a)$ on receipt 2, $31-x$ on receipt 21 | Both, before either of the other readings |

This establishes a distributional statement without a choice of prior. For **any** common distribution over initial routes at a given schedule, switching leaves the distribution of entire journals with 40 registered unchanged. With 8 registered it exchanges the two journals. If the route is fair, the marginal frequencies of those two journals agree as well. Compare individual matched routes or use a biased source to see the exchange. The law has supplied no random source in this experiment.

The third instrument is a check against overinterpreting that result. Using 19's own turns and only reports from 10 already received, [the translator](selector.py) reproduces every return date and both alternative reports on **4,040 returns**. It finds $j$ from the first short gap and computes $x=3\lfloor j/2\rfloor+1-r_j$ from the report $r_j$ carried from 10. The exact translation was checked retrospectively. The three settings admit one joint account with classical memory. No incompatible quantum measurements, complex amplitudes or Born weights follow.

## Scope and reproduction

Use shifts $s=0,6,17,19,22$. Raise worker thresholds and 10's second reading by $3s$, relay thresholds by $6s$. In the original two-buyer test leave the wait after 8's trigger unchanged. In both tests $j=21+2s$. Add $2s$ to the two reported counts from 40 and $4s$ to the turn numbers in the six-unit table. The refusal limits decrease by $10s$. In the three-registration table add $2s$ to the receipt numbers except receipt 2, and add $2s,6s,3s$ to the respective reports from 40, 8 and 10, leaving the first report used from 10 unchanged.

The predictions for shifts 17, 19 and 22 preceded the new native trials. Both intake priorities and both traversal orders agree. The six-unit series has 120 settings, including 40 with the predicted probe, 40 later probes with 10 misses, and 40 omissions. The registration series has 140 settings each run with three peers, including the earlier wait 68, omission and fixed-price controls. Traversals, priorities and related copies are checks of deterministic predictions. They give no independent statistical sample of late observers.

Run `python3 -IBS six.py` and `python3 -IBS selector.py` here. With simulator dependencies use `python3 -IB six.py --native` and `python3 -IB selector.py --native` to repeat acquisition in both traversals.
