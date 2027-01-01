# A one-grant test of relative timing

**2a and 2b · Level 2 and bounded Level 202.** P and H cannot tell from their complete mutual records whether a grant arrived early or late. Pay **one more unit at a different station** and H receives one reply in two opportunities, early or late respectively. P reads the difference in a single report. On half the pairs even changing P's registered clock cannot reveal the timing without the intervention.

The cause is measurable locally. The station receiving the probe can already pay for **two jobs or one**. The probe lets it reach its third door in only the first case. This is an active measurement of relative timing with a classical explanation. It provides neither a quantum phase measurement nor evidence of an autonomous particle clock.

[First two comparisons](timing.json.gz) · [Third comparison](later.json.gz) · [Native acquisition](acquire.py) · [Independent replay](check.py)

## What the observers do

Use the [eleven stations](../README.md) with the same blank masks and initial funding. P is 0 and H is 33 or 3. P pays A, B and H. H pays P and the near stations of two branches, C and D. C has three stations in order C1, M and C3. Each buyer numbers its direct partner payments. During this test the payment to each branch is part of the buyer’s same triple.

* **Prepare.** At M or C3 supply a single unit just after H's triple $j-1$ or $j$. These are the early and late alternatives. The laboratory schedules the source on H’s record. The two alternatives have the same cost. Use $j=65,86,107$ on separate releases.
* **Measure.** After C1 receives its $j$th purchase from H, give C1 one unit in either alternative. No ordinary service separates the late grant and the probe. They enter different stations. Allow the release to finish. H reads C1’s replies after its triples $j$ and $j+1$. P reads H’s reported credit on its corresponding direct receipts.
* **Compare.** On matched copies, omit the probe, move it to M or delay it at C1 until purchase $j+1$. In all three controls both P and H keep identical ordinary records and mutual credit reports through settlement between the early and late alternatives. On unprobed copies also try each possible working register of the opposite lane as P’s reporting partner. Each registration keeps every ordinary word unchanged.

In all **96 paired tests**, H reads **10** for early and **01** for late. Over the first 570 groups only these two positions change on C. Every D reply agrees. P's ordinary payment word agrees through settlement. Of all direct reports from H, only report $j+1$ differs. The count is a finite census across two placements, two orientations at each of two doors, two priorities, two source positions and three dates. These are matched experiments, with no assumed sampling probabilities.

On the unprobed copies, where C1's issue order is exit, M, H at the cut, the distinction is invisible to P under **all five registrations** on 48 pairs. On the remaining 48, M, exit, H is the order and only [M’s dates](../locate/middle/README.md) distinguish them. C1’s own ordinary book differs on every pair. An equivalence test must specify which observers can pool their records and which interventions they can perform.

## How work predicts a reply

Take separate copies just before admitting the probe. Hold all issues except at C1. Submit jobs with no more funding until the next payment fails. Count the paid issues and check the corresponding receipts at working neighbours. Let this count be $W$. Both alternatives put H third in C1’s next three issues. The probe brings the number of available jobs to $W+1$. C1 therefore pays H immediately exactly when $W=2$. It pays on the following purchase when $W=1$. No assignment of time to a service step enters the test.

P and H can check the implication separately. Put $r_j$ equal to H's credit on P's direct receipt $j$. Let $b_j$ be B’s reply predicted by repeating the first eight groups at P. The independent arm D has the same orientation and opening, so it gives the same bit, checked through 570 groups. Let $c$ be 1 for $W=2$ and 0 for $W=1$. H receives one from P plus the two branch replies. Its next report and available jobs are

$$
r_{j+1}=r_j+1+b_j+c,\qquad
W_H=1024+r_{j+1}-3j .
$$

Thus C1's work and P's earlier record predict H’s report. Conversely **P alone** can recover $c$ by subtracting $1+b_j$ from the difference of the reports. To measure $W_H$, stop a copy after H's intake and before its next triple. Enable H alone and count payments until failure, again without additional funding. Repeat one intake later. The [native meter](acquire.py) checks for the specific refusal to issue without a surplus. The replay checks the payer and receiver pages for all 576 stops.

| Challenge at C1 | Earlier $r_j$ | Next report, early / late | H jobs, early / late | H jobs one intake later, both |
|---|---:|---:|---:|---:|
| 65 | 114 | 117 / 116 | 946 / 945 | 944 |
| 86 | 151 | 154 / 153 | 920 / 919 | 918 |
| 107, B replied in group 3 | 188 | 191 / 190 | 894 / 893 | 892 |
| 107, B missed in group 3 | 188 | 190 / 189 | 893 / 892 | 892 |

**The third test changes the inference.** C repeats after 21 purchases, D after eight. Moving the challenge another 21 puts D at its third position. We predicted the last two rows before acquiring that comparison. The same credit 190 can result from either timing. The earlier B reading resolves the ambiguity. P's receipt dates, the reported H credits and H's available jobs are distinct readings.

At the first challenge P distinguishes the two cases on receipt 116, at the second on 153. The [reader](check.py) also checks the exact receipt for the third, counting other payments ahead of H in P's own priority. The treatment gives H access to a payment one intake earlier. It leaves no extra job one intake later. Sustained recurrence here still uses purchases from the initial reserves.

## Replay

Run `python3 -IBS check.py` with assertions. With NumPy and a C compiler run `python3 -IBu acquire.py` and `python3 -IBu acquire.py --later` for both native traversals through settlement. The extra registrations use separate copies of each unprobed release. The opening, source timing and probe are supplied.
