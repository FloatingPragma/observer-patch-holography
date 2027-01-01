# Which signal can the clocks use?

**Level-indexed repair v0.1 · 2a and 2b.** A report makes three deadlines around a triangle. With the same start and end, three comparisons the other way all miss. No choice of clock readings can give these three moving roles fixed reciprocal delays with guaranteed delivery. The same records admit a simple description from the stationary contacts. The final law remains open.

The [plan](PLAN.md) and [station selection](mount.py) were fixed in commit `883b836d4b` before collecting the books. The [inverse calculation](SIGNAL.md) asks which signals could pass this test in all directions, and where a physical clock would enter.

## Six questions with two common endpoints

Each role is a list of appointments. At appointment k read the station in the plan at its own close 2+2k. On these stations a close is every third receipt. Each question asks whether the later book, traced through matched tickets, already includes the earlier credit. The table gives the latest sender credit at the appointed close and one close later **at that same receiver**. Read each line separately. In particular a miss on one line does not cancel the next question.

| Earlier and later events | Complete Level 4 | Bounded Level 202 | Credit wanted | At deadline | Next close |
|---|---|---|---:|---:|---:|
| A0 to B2 | 616 to 1552 | 1580 to 1868 | 6 | 6 | 9 |
| B2 to C4 | 1552 to 624 | 1868 to 2426 | 18 | 18 | 21 |
| C4 to A11 | 624 to 3210 | 2426 to 60 | 30 | 30 | 33 |
| A0 to C2 | 616 to 10 | 1580 to 3090 | 6 | 3 | 6 |
| C2 to B6 | 10 to 1600 | 3090 to 932 | 18 | 15 | 18 |
| B6 to A11 | 1600 to 3210 | 932 to 60 | 42 | 39 | 42 |

These numbers name stations on the indicated release. The archive maps each to its address. No instrument or material object was carried from station to station. The motion is a change in which records we compare. No physical duration has been assigned to a close.

## Why changing clocks cannot remove the difference

Give every appointment its own date. Let the threshold from role i to role j be

    D(i,j) = send(i) + L(i,j) + receive(j),    L(i,j) = L(j,i).

Assume the earlier mark is included exactly when the date gap reaches D. The first three comparisons give a sum of thresholds at most date(A11) − date(A0). The last three give a sum strictly greater than that same number. Yet each sum contains each arm once and each of the six costs once. This contradiction uses no shared tick rate, length formula, synchronization or curvature assumption. The use of a **single date at each intermediate appointment** and the guarantee in both directions matter.

A different delay for each directed arm works. So can a change in the arms over the experiment, or a queue that withholds an available report. The six answers alone cannot separate those explanations. Even perfect comparisons here would leave open which signal a physical observer uses for ranging.

## What the books predict

Each working station issues to all three doors in each of the first 25 exchanges. The even station issues before intake. An odd neighbour receives before issuing. Along a matched pair of contacts a report from an even close can advance one step by the next even close. Every such step occurs and a report remains available. By induction the latest source close included at close n is max(0,n−d), with d the shortest number of these steps. The induction counts local issue and receipt groups. It uses no date of a repair.

We checked distances through the entire working network, including paths outside the chosen chart. On all 31 named stations they equal H(x,y) = max(|x|, |y|, |x+y|) for the displacement in the roster. Thus for an offset p between two roles and a list advancing v per close, a gap t suffices exactly when H(p+tv) ≤ t. The chart and list are supplied to organize the comparison. The contradiction above uses just the six answers.

| List | First possible gaps in appointments, A to B to C to A | A to C to B to A | Marks included out of 594 |
|---|---|---|---:|
| Stationary | 3, 3, 4 | 4, 3, 3 | 450 |
| Advance one step every two closes | 2, 2, 7 | 3, 5, 6 | 417 |
| Reverse the lists | 6, 5, 3 | 7, 2, 2 | 417 |

The gaps are per arm, each read within the appointment range. Totals beyond 11 would extend past the list. We compared all 66 increasing appointment pairs for all nine ordered role pairs, including returns to the same role. All 7,128 answers and latest closes matched across three lists, two priorities and both releases. These comparisons reuse books. The stationary list admits reciprocal thresholds. Reversing the motion and the order of the gaps exchanges the passing and failing directions.

## How small and how fragile?

For the advancing list let F and R be the sums of first successful gaps on the forward and reverse arms. A comparison with all three hits and all three opposite misses needs F ≤ R−3. When each reverse gap is at least two, that condition also suffices. Allocate F appointments among the three reverse legs, giving at least one and at most the first successful gap less one to each. Here F=11 and R=14.

For integer offsets and this fixed drift, **11 is the minimum** total number of appointments elapsed. The shortest possible longest side in H is 7. A successful leg in k appointments has H(p) ≤ 3k by the triangle inequality. If F ≤ 10 every side is at most 15 by taking the shorter part of the circuit around it. [An integer check](bounds.py) exhausts all triangles with side lengths at most 15, covering both possible improvements. This concerns precisely this three-hit, three-miss design.

Every hit is exact and every miss is short by one close. An error of one close can spoil the test. On a sufficiently large regular chart, multiply the initial offsets by four. Use appointments 0,9,18,47 and 0,8,26,47. Then the forward legs have 2,2,1 closes to spare and the reverse legs lack 4,2,3. That is a prediction for a larger chart only.

The [stationary follow-up](ERROR.md) uses other stations on the same releases to bound the error of any quadratic law of travel. It allows separate sending and intake costs at every station. [Changing partners at the same events](MATCHINGS.md) raises the necessary relative error above 8% in squared flight time even with different handling costs at each event.

## Replay and custody

Both releases use placement 1 and seed 61725 with the [opening grants](PLAN.md). Level 4 has 10,200 working stations and 28,440 units. The bounded Level 202 preparation has 6,426 working stations and 26,600 units. The absorbing edge belongs to this preparation. The chart bases are (916,906,926) and (1116,914,918). Neither result extrapolates to the whole Level 202 sphere.

[Acquisition](acquire.py) runs through settlement and checks the full fingerprint in opposite traversal order for each priority. Each archive keeps the first 25 groups per working book and the settlement fingerprints. On ordinary priority, six separate registrations per level place the two native monitors on the sender and an odd final payer on a shortest path. The code checks all ordinary books through settlement after address matching. The monitor's last receipt in each group gives 150 source credit checks per level. These replicas check the reading procedure, without supplying independent samples.

[Verification](verify.py) matches issue and intake ordinals and payloads, then propagates sets of earlier closes. It also walks individual tickets backwards around each deadline and opens the monitor columns separately. [Tests](../../../../test_drift.py) change a received bit and a reported credit separately. The decompressed SHA-256 values are

* [Level 4](level4.json.gz) `b399d2951f8650d33127699674eb3fecb48f66b0c0fd515613833ada45f21d39`
* [Bounded Level 202](level202.json.gz) `c00ab38012e9e2862c4a4cc5edd411bebc8d1c67774f7a0a213d6e31089adc79`

From this directory use Python 3.10 or later. The last command requires NumPy and a C11 compiler.

```sh
python3 -IBS verify.py
python3 -IBS bounds.py
python3 -IB acquire.py
```
