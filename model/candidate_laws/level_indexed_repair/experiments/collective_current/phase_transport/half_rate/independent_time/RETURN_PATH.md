# Two returns along the same eight links

**2a and 2b · OW-03 and OW-30 · Retrospective.** On a single [two-payment launch](TURN_PAIR.md), U follows one chain of eight payments through the launch and another after it. The first comes back after **three** gaps between U's clock marks. The second takes **four**. Even if the two kinds of gap have unequal durations, the second chain takes longer whenever each kind repeats. The launch uses two special opportunities to pay. The comparison leaves open where on the route the time difference arose.

[Reader](return_path.py) · [Launch records for triggers 9 and 12](turn_both.json.gz) · [Triggers 3 and 6](turn_shift.json.gz) · [Clock comparison](MIDPOINT.md)

## Identify the two returns

Use opening 3 of the [passive experiment](PASSIVE.md), counting from zero, with no source labels. At X's receipt $3n$, for $n=1,2,3,4$, let X pay H and H pay V from their existing stocks. Then release the apparatus with no further commands. The two bounded Level 202 placements use collars 28 and 32 with opposite scans. Also use the complete Level 5 sphere. Each mounting has both receiving priorities. These **24 histories** repeat one design.

| Role | U | C | X | H | V | Y | D | P | S | O |
|---|---|---|---|---|---|---|---|---|---|---|
| Level 202 | 65180 | 65183 | 65176 | 65165 | 65166 | 65163 | 65178 | 65157 | 65171 | 65161 |
| Level 5 | 2034 | 2039 | 2036 | 1995 | 1998 | 1993 | 2032 | 2045 | 1941 | 1997 |

At U interleave receipts from P and S as $P_1,S_1,P_2,S_2,\ldots$. Start at $P_m$, with $m=n$ and then $m=n+1$. Follow

$$
U\to C\to X\to H\to V\to Y\to D\to C\to U .
$$

At each indicated receipt, find the next consecutive block of issues in that observer's book. Take its unique payment to the next observer, even if some other neighbour was paid first. Count this payment's ordinal on its directed link. Match it to that same ordinal in the next book. This is a chain of comparisons. It does not track a particular unit of money.

| Link | UC | CX | XH | HV | VY | YD | DC | CU |
|---|---|---|---|---|---|---|---|---|
| Ordinal | $m$ | $m$ | $m$ | $m$ | $m+2$ | $m+1$ | $m+2$ | $m+2$ |

The first traversal includes exactly the two launch tickets. The reader matches their sender, recipient, outgoing and incoming doors, debit and credit numbers. Neither launch ticket appears on the second traversal.

* From $P_n$ the last payment from C arrives beside $S_{n+1}$. Their order reverses with priority.
* From $P_{n+1}$ the last payment arrives beside $P_{n+3}$. This order also reverses.

For example, after the launch at X's ninth receipt, U traces $P_3$ to the fifth return from C beside $S_4$, then $P_4$ to the sixth beside $P_6$. In each history U sees the returns locally. Identifying their routes takes the other books.

**A distinction at V.** On the first traversal the consecutive receipts at V read Y, O, H or O, Y, H. Y and O exchange places. The special payment from H stays last. Giving all three a common time would add a premise. Start the V to Y passage at that specific receipt from H. On the second traversal the corresponding receipt stands alone. The comparison uses no equality of arrival dates at V.

## What U can infer

Assume the tested priority reversals at U identify coincident arrivals. Let $R$ be the duration from $P_i$ to $S_i$ and $L$ from $S_i$ to $P_{i+1}$. Assume each positive duration repeats over the comparison within this run. U then measures

$$
T_1=2R+L,\qquad T_2=2R+2L,\qquad T_2-T_1=L.
$$

The [midpoint argument](MIDPOINT.md) gives $R=L$ under its additional passage assumptions on these releases. The difference above needs only repeating gaps. With unrestricted durations, even its sign is open. For instance assign the first two gaps from $P_n$ duration two each and the next four duration one each. The same order of marks then gives $T_1=5$ and $T_2=4$.

In any common comparison of these events, define each passage from its specified incoming receipt to the matched receipt at the next observer. Durations telescope. With recurring gaps, at least one passage is longer on the second traversal by at least $L/8$. If the other six passages transfer unchanged, the two passages through the special issues at X and H together take $L$ less on the first traversal. An extra response delay at V, for example, could change that attribution. This test measures no isolated flight duration. The ordinary free evolution alone is not tested by comparing its delay against a route containing the launch.

Run `python3 -IBS return_path.py` here to check the two routes in each history, including the [launch and clock checks](turn_pair.py). The two priority orders are separate runs. The interpretation of their reversals as exact coincidences is conditional.
