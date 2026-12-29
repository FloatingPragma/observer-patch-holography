# What can stay with one freely moving excess? [OW-01, OW-04, OW-12]

**1, 2a, 2b · Observer 15 can distinguish a release from 0 and a release from 1.** Yet a third trial forces any sharp reading that travels unchanged and is readable at every arrival to agree on both.

- **15, credit 91.** A release from 0 and one from 2 give identical books at 15. Even the four incident packets through collection agree, including both clock stamps and all ten original-page slots.
- **17, credit 93.** On that very flight from 2, 17’s book and all four packets match those of a release from 1. The unit visits 17 before 15 in this trial. No comparison of elapsed time between their clocks is needed.

If the quantity stays with the excess and each receiver can read it, the first equality gives $q_0=q_2$ and the second $q_2=q_1$. The complete set of comparisons gives **one common value across all 38 releases**. This result needs no additivity, no sign rule and no choice of outlet weights. It does require the same quantity to persist through every handoff. It permits zero.

[Observer books and packets](books.json.gz) · [Independent reader](read.py) · [Acquisition](acquire.py) · [Scope of the follow-up](PLAN.md) · [Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=charge-coverage)

## What the observers can compare

Start with the same cleared Level 0 bank, placement 1, seed 5007, four original units per working register. On separate copies admit one extra unit at each of the 38 workers. No further funding or steering occurs. Only the register with two units can pay. The matched issue and receipt transfer the sole excess until collection. This identifies the moving excess by the same [persistence criterion](../../../../../experiments/collective_current/README.md) used for OW-04. It says nothing about which of the two individual holdings a payer passed on.

All **1,841** working arrivals across **1,879** payments are marked at their recipients’ local credits. At an arrival give the reader the owner’s complete journal through collection and the position of the arrival in that journal. Enlarge this record by every incident packet, including outgoing ones. The journal itself exposes only a subset. For a larger panel include every register reachable in at most $r$ working contacts, with its entire journal, packets and local prefix at the marked transfer. The prefix is an additional comparison supplied on a stopped copy. Funding within the panel is visible. The shared opening is fixed. This construction gives an upper bound on passive information. It requires no global clock or assumed spatial radius.

The acquisition reproduces every continuation with uninterrupted native service and checks every carried field while reversing independent service order on stopped copies. The reader reconstructs the route, packets and both ends of each issue from those books and the opening. For example, at 25 both grants 0 and 1 give identical compact words. The first carried date of 0 is 102 or 103. The enlarged reader detects the difference.

## How many distinctions can survive?

Join two sources whenever at least one marked arrival has the same receiver, credit and full panel view on both flights. A passive reading may use a different function at each observer. Equal inputs there still give equal outputs. Constancy during a flight propagates each equality to the next matched encounter. Components are sharp on this finite menu. Assign any value to each component and look it up by the marked view. No view can demand two different values.

| Maximum working contacts from receiver | Directly matching source pairs | Separate components | Largest component |
|---:|---:|---:|---:|
| 0 | 415 | 1 | 38 |
| 1 | 252 | 2 | 36 |
| 2 | 64 | 14 | 13 |
| 3 | 22 | 24 | 5 |
| 4 | 2 | 36 | 2 |
| 5 | 0 | 38 | 1 |

With immediate neighbours included, 17 and 18 form the second component. A table can assign them half and everyone else one. The one-receiver theorem alone cannot exclude such an extended reader.

## Three contacts suffice with the restored-batch premise

Now assume additionally that the same source increments add and depend only on six cumulative outlet counts and the future compact payment responses. The [restored-batch proof](../TRANSPORT.md#what-the-detector-must-preserve) then gives $q=Vg$ for the measured $38\times6$ matrix $V$, even if the detector is nonlinear. No relative sign or second standard is supplied. Five of the 22 equalities at three contacts suffice.

| Releases | Receiver | Local credit | Workers in the matching panel |
|---|---:|---:|---:|
| 8 and 25 | 12 | 92 | 21 |
| 16 and 27 | 13 | 91 | 21 |
| 5 and 16 | 4 | 99 | 22 |
| 5 and 24 | 34 | 55 | 15 |
| 10 and 12 | 25 | 77 | 18 |

Place $V_0$ above the five differences of the named rows, in table order. The determinant is $13/13996800$. Every row of $V$ sums to one. Thus $g_i=q_0$ for every outlet solves the equations and is the unique solution. **All 38 responses must equal the same standard.** If the five differences are bounded by $\epsilon$ in a common unit, exact inversion gives $|q_1-q_0|\le(73/52)\epsilon$ and a worst-case bound $(2471/52)\epsilon$ over all sites. If the standard is exactly one, $\epsilon<26/2471$ excludes an exact half for every single release.

**At four contacts the implication fails.** For example, observer 8 now enters 12’s panel and can tell a direct grant from an incoming payment. Only pairs (16, 27) and (22, 35) retain matches anywhere. Outlet gains $(-39999,5229,43599,-8109,0,0)/160$ in order 32 through 37 satisfy both equalities with $q_0=1$ and $q_1=1/2$. This is a compatible assignment on the enrolled views. It supplies no measured half and no proof of an active physical detector.

## An active test at every arrival

**Observer 10 tells two sources apart on its very next receipt.** At credit 97, 10 has matching passive records from donors 20 and 36. Give 10 one more grant on a copy at this receipt. After two issues, 10 hears from 1 in the first arm and 19 in the second, on credit 98 in both. This control needs no judgment about how long to wait for a missing signal.

At all 1,841 marked arrivals, make the same intervention at the receiving worker before the next issue. Allow unrestricted service to collection. The detector may retain the original passive trial and the recipient’s entire printed journal in the challenge. On wider panels include every member’s compact challenge book. Only the passive arm includes every carried page and stamp. Reversing the order of independent work reproduced every challenge book. The 3,682 trials cover 139,411 subsequent payments per order.

- **One receiver.** Directly matched pairs fall from 415 to **317**. At 15’s credit 91 the two ten-entry continuations for 0 and 2 still agree. At 17’s credit 93 the same holds for 2 and 1. All 38 donors remain connected. Any common sharp property of the moving excess recoverable at every arrival by this detector must still agree on every donor. This statement concerns the reading just before the added grant. No persistence through the two-unit interaction is assumed.
- **Three contacts.** Eleven pairs survive. Compare (5,16) at 4’s credit 99, (8,25) at 12’s 92, (11,14) at 25’s 77, (14,29) at 33’s 55 and (16,27) at 12’s 92. With the same restored-batch premise and source 0 as standard the determinant is $-11/55987200$. The common solution remains unique. At four contacts only (22,35) survives, so the previous half calibration remains compatible.

[Follow-up plan](PROBE_PLAN.md) · [Challenge records](active.json.gz) · [Run `python3 -IBS probe_read.py`](probe_read.py) · [Native replay with `python -IB probe.py`](probe.py)

## Where this leaves charge

The [signed reading](../README.md) evades the implication in a measurable way. A changed door at the previous payer can keep +2 while the excess continues with a different value. The present theorem excludes any distinction between two signs encoded **only** in a persistent, locally readable property of that one moving excess on these trials. A field with a measurable response elsewhere, or an interaction with another type of probe, could distinguish the signs. A sharp whole reading on every single release would extend to additive combinations in that standard. Whether actual isolated electric products are covered is still open. To decide between the accounts, compare a probe at the old payer and at the new recipient after 12→15, using a direct grant to 15 and the 3→12 transfer as controls.

Run `python3 -IBS read.py` here to check all coincidences, bounds and counterexamples. Run `python -IB acquire.py` with the reference law’s NumPy and C setup to repeat the 38 trials.
