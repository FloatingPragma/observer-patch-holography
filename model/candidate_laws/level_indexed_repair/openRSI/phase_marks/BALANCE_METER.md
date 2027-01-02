# Can 3 and 23 measure the balance at 10?

**2a and 2b · bounded Level 202, opening 1486 · OW-26/27 calibration.** Yes. On a stopped copy the two relays can recover the balance with ordinary service, two clearances and **one new unit at 10**. The decoder uses only payments written by 3 and 23. It recovered every one of 2,385 choices of cut and balance in each priority. One grant is necessary in the worst case even if the other seven observers pool their full ordered payment records.

This is a measurement of the proposed source in payment units. Converting a payment balance into physical energy and showing which energy contributes to gravity remain open.

[Read the evidence](balance_meter.py) · [First acquisition](acquire_parity.py) · [Stopped copies](acquire_balance.py) · [Why these endpoints matter](PARITY_WORK.md)

## What 3 and 23 do

Start after the first clearance of the [104 contrast](ENCLOSED.md). Use the arm funded at 10. The only two workers exchanging payments with 10 are 3 and 23. Its other door drains to collector 42. The sequence of issues repeats **3, 23, 42**. Stop just after an issue to 42, at the end of that service. Use a common marked cut with all receipts of the service entered. Call the unknown balance there B.

1. Withhold all future funding and let the copy clear. On their own receipt clocks 3 and 23 count a and b new receipts from 10. They also count their combined f issues back to 10.
2. Give 10 one unit and clear again. Ask 3 whether it received anything from 10 in this second part. This answer is a bit h. A negative answer requires certified clearance.
3. Predict
   $$
   B=1+n-f,\qquad
   n=\begin{cases}
   3b+1& a=b+1,\\
   3b & a=b,\ h=1,\\
   3b-1 & a=b,\ h=0 .
   \end{cases}
   $$

**Proof.** Let n be the number of issues by 10 before the second admission. Counting the repeating doors gives the first case and leaves two possibilities for equal counts. At clearance every worker retains one unit. With $n=3b$ the new grant therefore sends 10's first payment to 3. With $n=3b-1$ the grant goes straight to the collector and the network is quiet. No later traffic can erase a receipt at 3. Finally $B+f-n=1$. This proof allows any amounts initially present elsewhere, provided the stated doors, complete settlement, retained unit and exclusive funding hold.

The marker and two clearances are laboratory conditions. The cut is specified by a completed local posting. The decoder receives neither its position, the grant schedule, B, nor the contents of 10's book. Each trial follows one preparation until its chosen cut. The subsequent assay changes that copy. No trial needs to undo any earlier record.

## Why the unprobed histories do not suffice

In the original comparison 10 starts this segment with one retained unit and 103 additional units. After j entries with r receipts its balance is $104+2r-j$. In particular the [eight observed changes](RESETS.md#from-signed-records-to-the-one-bit-test) follow from the entry numbers and the specified preparation. With a new grant schedule, 10 can still include its own funding record. What could another observer establish from the **payments alone**?

Keep the same total of 103 units, all at 10. Permit the laboratory to hold some back and admit them between committed services. Continue to final clearance. Demand exactly the original eight ordered payment books, including every issue and receipt. Hide only the funding marks and the laboratory's cuts from the payment comparison.

At collector posting i of 10 let $m_i$ be the original balance less one and $d_i$ the units still withheld when that posting completes. The new balance is $1+m_i-d_i$. The **exact** possibilities are

$$
 0\le d_i\le m_i,\qquad d_{i+1}\le d_i,\qquad d_i\text{ integral}.
$$

Necessity follows from payment conservation, the fixed total and retention of one unit. For sufficiency, the books show 47 consecutive groups of three issues, with zero to two receipts between groups and none within a group. In the original run with no later grants the first 46 groups leave a positive surplus. Each group starts at a fresh visit and completes at its third issue. Indeed a short visit would exhaust the surplus and require a receipt before any further issue. The first issue of group 47 likewise starts a fresh visit. The last two collector postings, at entries 179 and 185, have $m_i=0$.

Start with $103-d_1$ new units and admit $d_i-d_{i+1}$ immediately after each of the first 46 groups. Before group i the original spare stock is $m_i+3$. Even with $d_i$ withheld all three issues are paid. All other workers see the same inputs in the same order, so induction preserves the bookings and every payload. By group 47 all units are in. The final part and all further common payment experiments that ignore the funding marks agree. This last conclusion uses equality of the working data driving the service once the funding has caught up. The authors' earlier funding records remain different.

**46 independent parity choices.** The spare amounts decrease by at least one per group through 47, hence $m_i\ge47-i$. Prescribe any parity differences $e_1,\ldots,e_{46}$ relative to the original, followed by $e_{47}=0$. Put

$$
 d_i=\sum_{t=i}^{46} (e_t\mathbin{\mathrm{xor}}e_{t+1}).
$$

These numbers obey the bounds and have the desired parities. The last two answers are forced. For just the sixteen endpoints of the eight flips, apply the same construction on the selected cuts and release each unit just after the corresponding selected endpoint. The number of transitions including the final return to zero is the **minimum** number of units that must still be withheld at the first selected endpoint. Every change of parity of the deficit requires at least one unit. The spare amounts there are

$$
 91,88,\quad76,73,\quad61,58,\quad48,45,\quad37,34,\quad
 33,30,\quad20,17,\quad5,2 .
$$

Thus all 65,536 patterns are possible even with 87 units initially admitted and the rest of the early funds added just after the first three issues. This is a statement about a family of alternative preparations. No randomness or freedom to change grants is attributed to the original fixed preparation.

**The stop has to exist.** Every vector above has a realization with all 48 stops. Equal books and equal balances do not guarantee the same stops in every realization. In a [separate native control](stop_72.json.gz), start with 40 extra units and compare two schedules. Admit 3, 2 and 58 units just after entries 68, 72 and 75 on one copy, or 70, 73 and 75 on the other. At both priorities every payment, every balance at the 48 collector postings and the later probe at 40 agree. Around entry 72 the first program commits groups 70–72 and 73–75. The second commits 70, 71–73 and 74–75. Both have balance two immediately after posting 72. Only the first offers a committed stop there. This grouping is a control on the apparatus, separate from the observers' signed words.

## Native controls and blind decoding

The [original panel](../clock/returns/MENU.md) has 144 histories funded at 10 and two distinct sets of signed words in this segment. Use shift, route and command zero, thresholds 113 and 118, ordinary and reversed intake priority. Repeat with reversed worker traversal. Each acquisition checks the original prefix and the suffix up to first clearance. Traversal repeats check order independence. They supply no extra independent samples.

* **Same payments, different balances.** [23 schedules per priority](parity_grants.json.gz) include the original, one admission after each selected cut in turn, combinations including all eight flips neutralized, and two units held back until just after entry 175. Twenty-two programs reproduce the complete eight payment words and the subsequent 26-unit probe at 40. Three units withheld through first settlement change 10's word at entry 175. The subsequent probe still agrees. The general count of histories above follows by proof.
* **Marked stops.** [The first 247 choices](balance_replies.json.gz) per priority start with 87 further units. Admit $16-d$ after entry 3 and hold d through a selected endpoint. At each of the sixteen cuts use every d from zero to the smaller of 16 and the available surplus. The relay formula recovers all answers.
* **Every cut and balance.** [The larger panel](all_balances.json.gz) admits $103-d$ at once and visits every collector cut still possible with this deficit and an unchanged prefix. There are $\sum_i(m_i+1)=2385$ distinct choices per priority. This covers the **range of balances** at each cut. It does not sample every possible history of previous admissions. All 247 overlapping trials have identical payment prefixes and both identical continuations across these two funding methods.

| Case | Ordinary priority | Reversed priority |
|---|---:|---:|
| More receipts at 3 than at 23 | 647 | 647 |
| Equal counts, probe reaches 3 | 1,136 | 1,136 |
| Equal counts, probe misses 3 | 602 | 602 |
| Incorrect balance | 0 | 0 |

**Why the last grant matters.** Take entry 18 with five or six units withheld. The balances are 87 and 86. All seven other full payment books through the first assay clearance coincide, including the order. Both have $a=b=40$ and $f=34$. The probe reaches 3 only for 87. There are 338 such ambiguous pairs per priority when pooling the other seven words at a given cut before probing. Even with the probe, using only 3's two signed words and the cut number leaves 2,181 distinguishable reports among the 2,385 choices. Using only 23 leaves 2,210. This proves necessity for the specified ordinary clearance test, with funding hidden and without asking 10 for a report.

## A release test using only measured balances

On the original fixed-funding preparation, 40's receipts 1, 4, 7, 10, 13, 16, 19 and 22 enclose [seven disjoint windows through 23](FALL.md#what-the-records-establish). Keep only collector postings strictly inside each window at 10. Here are the relay answers from the stopped copies for these 31 cuts, the same in both priorities.

| Receipts at 40 | Balances at 10 in order |
|---|---|
| 1–4 | 96, 94, 92, 89, 88 |
| 4–7 | 81, 79, 77, 74, 73 |
| 7–10 | 66, 64, 62, 59, 57 |
| 10–13 | 49, 46, 45 |
| 13–16 | 38, 35, 34, 31, 29 |
| 16–19 | 23, 21, 18, 16, 14 |
| 19–22 | 6, 3, 1 |

The receiver test uses the same procedure each time. It needs no separate resolution of issues within a service, and its answer omits the signed peer. The following physical premise is stronger than repeatability of this procedure on the law. In each window require the measurements to be samples of **one autonomous quantum instrument** at increasing dates on undisturbed copies with certain outcomes. The future clearance and probe must implement one fixed measurement without a time label, side information or preparation-dependent aid. Cover the whole excitation driving the distinguishable records, including any relay memory or controller that could supply the answers. In particular, the fact that the answer equals a local balance on the tested preparations cannot by itself locate this generator at 10.

Measure each gap in units of $\hbar/E$, with E the mean excitation above a lower bound in that window. Distinct certain answers are orthogonal. Their intervening gaps give zeros of a single spectral average. For three answers, two equal gaps cost at least $4\pi/3$ in total by the [equal-spacing theorem](PERIOD.md#a-finite-word-fixes-three-minima). Two unequal gaps cost more than $16/3$ by the [two-zero bound](QUARTERS.md#two-distinct-zeros).

For five answers the four gaps cost at least $(16+4\pi)/3$. If the minimum occurs once, the two shortest are unequal and the two longest cost at least as much. If it occurs twice, match each minimum with a larger gap. Either way the total exceeds $32/3$. If the minimum occurs three times, two are adjacent. Those two cost at least $4\pi/3$, and the remaining unequal pair more than $16/3$. Four equal gaps cost at least $16\pi/5$.

With five windows of five and two of three, the summed action in units of $\hbar$ is at least $L=(80+28\pi)/3$. Keep [the optical and gravitational premises](FALL.md#the-physical-premises), including static spherical Einstein balance, positive energy coverage by this same source in 40's units, causal propagation and an outward tangent pilot from 19 with arrival sine at most one half and spacing ratio at least one. Write T for 40's measured duration from receipt 1 to 22, g for the initial inward local acceleration of a probe released from rest at 19 and $\ell^2=G\hbar$ in light-speed units. The [crossing and release bounds](FALL.md#predict-the-release-without-using-it-in-the-fit) with fourteen disjoint crossings give
$$
 T^2>56(2.411)L\ell^2,\qquad gT^3\ge882L\ell^2,
 \qquad\boxed{T>86.9\ell,\quad gT^3>49\,381\ell^2.}
$$
Keep the release independent of the fit. These bounds concern the whole source. They are weaker than the [full contact test](FALL.md) and require fewer accessible samples. The probe payments made **after** stopping do not enter the elapsed time or action of the undisturbed experiment.

## What the balance can and cannot calibrate

On the original preparation, the assay measures the two endpoints of every flip independently of 10's private account. A classical device could do this. At a fixed entry j, all compatible preparations with the original funding have the same balance parity. A phase acting just on that bit gives a common scalar on that sharp sector. On a classical mixture of the two sectors it changes neither weight. Reading a posting number therefore supplies no positive phase contrast.

There is a grant-independent alternative reading. At the later endpoints of the eight pairs the cumulative counts of issues to 3 and to 23 both equal

$$
 6,\ 13,\ 20,\ 26,\ 31,\ 33,\ 39,\ 46 .
$$

Each earlier endpoint is one count lower. Both recipients can check these numbers by matching their own receipts. For the parity of the number of **issues** at 10, each complete group contributes three, so the later answers split four odd and four even. For **balance**, the original split is five and three. With the same quantum drive assumptions and uniform stops over the union, the [fixed-odd phase test](PARITY_WORK.md#a-second-comparison-with-no-adjustable-scale) predicts zero versus one quarter of the positive destination contrast respectively. This distinguishes the proposed detectors. Each needs a fixed phase-sensitive instrument, beyond the payment decoder.

The two-relay assay establishes an observable endpoint reading. Its action on coherent inputs, the physical sampling dates, and the identification of the measured balance with gravitating energy remain unproved. The [remote control](COVERAGE.md#a-control-which-breaks-coverage) still matters. No elapsed time, energy per unit or new gravitational strength is inferred from an admission.

Run `python3 -IBS balance_meter.py` in this directory. To reacquire the two trials in the model environment run `python -IB acquire_parity.py` and `python -IB acquire_balance.py`. The readers check the archived bytes. The stop control also stores the committed ranges of issues around entry 72. The acquisitions compare native continuations with those archives. The first six fields of each panel key follow the original menu. Each entry in the first archive holds a program tag, the actual admission cuts and amounts, the eight payment words and the later probe. Each stopped trial in the other two archives holds d, j, the eight prefix lengths in the original segment, then the words up to the next two clearance marks in order.
