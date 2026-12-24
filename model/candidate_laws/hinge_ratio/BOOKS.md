# Can the observers correct a false history and predict the next delivery?

[Plan and correction](BOOK_PLAN.md) · [Reader](books.py) · [Trial](book_trial.py) · [Tests](test_books.py) · [Ratio](book_return.json) · [Pairs](../hinge_pairs/book_return.json)

**Yes, in all ten tested releases.** On Hinge Ratio and its Hinge Pairs control, the observers recover the first four deliveries even after a receiver reports someone else’s entire history. Each candidate then predicts the fifth group on its own runs. The other candidate misses at every home, even with a free gain. The final law remains open.

## 1 and 2b · A check shared by two laws

The comparison uses three copies of a number already present in the records. It adds no parity packet to either law. The supplied chart identifies the contacts and the three corresponding slots. The first group is distinguished and measured in common units. The detector groups nine words at a home. A fault changes a report **after** delivery. It does not change the repairs or subsequent physical sends.

**Launch.** Each recipient receives the same magnitudes from a sender, after slot matching. Two good recipients fix its three launch counts $q$. The sign on an oriented contact has three witnesses. Either endpoint reads it directly with the appropriate orientation. For the third witness take the product of the other sides around the first corner. Read each from an endpoint outside the two in question. Such an endpoint exists since no other side joins the same homes. The product is the missing sign because the settled vote is positive. If the endpoints disagree, one is faulty, so the outside comparison is reliable. Without the corner vote, reversing just one contact at both ends leaves two compatible launch records differing at two homes. One faulty endpoint can hide which record was sent.

**Following groups.** Write $x_{hj}$ for the preceding input from $j$ at sender $h$. In aligned signs and slots the following reply satisfies

$$
y_{hj}+x_{hj}=Z_h.
$$

All three recipients see the same right hand side. This equality holds for both [Hinge Ratio](README.md) and [Hinge Pairs](../hinge_pairs/README.md), with different values of $Z_h$. Given the corrected inputs, two of the three recipients recover it. This proves by induction that a single faulty receiver per group is correctable in calibrated records, even if the fault moves.

For the comparison alone, the minimum number of receiving homes that can differ in the first differing group is three. The lower bound follows from correction of one error. Two records at distance at most two would admit a report one error from each. To attain three, vary just one slot of the last $Z_h$. Exactly three recipients change. Replace two of the three reports and the reader accepts the alternative. The alternative satisfies the comparison. It need not satisfy the particular dynamics that set $Z_h$. This is classical error correction at the record interface. It gives no quantum update or protection for a particle.

## 2a and 2b · Unknown local gains and order

Withhold the entire fifth group. Leave the first group in place. Independently at each receiver shuffle groups two through four and multiply each group by its own positive rational. Use the [registered openings](BOOK_PLAN.md) and the same distortions on both laws. Test clean books, a sign reversal of the entire book at home zero and replacement of that book by home one’s reports. The faulty address is hidden and fixed. In a separate calibrated check, at group $t$ replace the book entry of home $t-1$ with home $t$.

Suppose two recipients $j,k$ are comparing candidate triples $a,b$ from sender $h$. The raw triples include the unknown gains. The possible positive corrections $u,v$ obey

$$
u a-v b=x_{hk}-x_{hj}.
$$

Eliminate $v$ by taking two-slot determinants with $b$. For $b=0$ use the original equation. Keep a positive solution for $u$ only when every remaining row agrees. If the equations leave it unrestricted, keep all possibilities. Omitting the positivity test on the eliminated variable can only leave more possibilities.

A receiver compares each proposed entry against each of six other receivers, two through each sender. Try every position in the other book. The six peers are distinct on these screens. For an honest book at least five comparisons admit the correct entry and gain. Retain every solution with at least five votes, including ties. Each honest book giving a unique nine-word answer must therefore be correct. An untrusted book can supply at most one wrong answer in a sender’s three votes.

Two agreeing answers fix the sender’s reply. Any known nonzero triple then fixes the possible gains on a remaining book. Keep only a unique scaled report compatible with all its known triples. Repeat until every sender is known or no more answers follow. The reader retains even earlier candidate positions when searching for the next answer. This conservative test needs uniqueness of the **words**, without requiring uniqueness of a label on identical records. No internal memory, launch seed, gain list or choice of dynamics enters the reader.

## 2a · What happens next?

Now use either candidate to predict delivery five. The launch gives $r=\sum_i q_i-4$ internal lanes per corner. Use [the boundary balance and internal recurrence](README.md#independent-execution) through the fourth group. The launch itself rotates $(q,0)$ to $(0,q)$ before the first arrival. The first implementation omitted that turn and missed **every home on both laws**. The first three releases per law below are corrected replays. The [reserved follow-up](BOOK_PLAN.md#forecast-correction) tests the correction on two more openings per law. The first four groups and their reconstructions on the original trials are unchanged.

| Opening | Homes | Exact on own law, per law | Other law even allowing independent positive gains |
| --- | ---: | ---: | ---: |
| 14130318 | 20 | 20 | 0 |
| 14130319 | 80 | 80 | 0 |
| 14130320 | 320 | 320 | 0 |
| 14130322 | 20 | 20 | 0 |
| 14130323 | 80 | 80 | 0 |

All nine words at a home must agree. Each successful reconstruction was checked word for word. The three damaged or clean versions of the same preparation count only once. Each law gives 520 predicted groups of nine, including 100 on fresh openings. These homes share histories. They are not independent statistical samples.

In the receipts each pair counts the receivers without a unique initial answer and the propagation rounds needed to complete the group. In the 320-home clean comparison for group two, 15 receivers on Ratio and 16 on Pairs gave no initial answer. One propagation round sufficed. Even the false book could be replaced from its senders without trusting its own reports. The [files for Ratio](book_return.json) and [Pairs](../hinge_pairs/book_return.json) include the seeds, roots, priority and execution digests. Pairs uses the [same normalization](PROBE.md) as in the source test.

## What remains undetermined?

These tests distinguish the response laws on these records despite unknown local gains after launch. They still use exact ratios, registered slots and a supplied launch comparison. They cannot establish proper time. For example, assign successive local events labels $0,1,2,3,4$ or $0,1,3,6,10$ and keep the same record correspondences. All the above comparisons and predictions agree. The two assignments disagree about ratios of successive durations. They illustrate the information missing from this comparison, without claiming that either assignment is an independently calibrated clock.

~~~sh
python -B -m model.candidate_laws.hinge_ratio.book_trial
python -B -m model.candidate_laws.hinge_ratio.book_trial --control
python -B -m pytest -q model/candidate_laws/hinge_ratio/test_books.py
~~~
