# The shortest workload that keeps the joint price

**2a · OW-03 and OW-30.** At two consecutive appointments the same 32-payment job costs **33 grants** for two first or two opposite launches and **34** for a first beside an opposite launch, using separate copies. These totals are the minimum over every ordering of the payments and every placement of new grants among the three workers. Changing one worker's quota by a single payment in either direction removes the distinction.

[Local forecast](PLAN.md) · [Native orders](orders.json.gz) · [Acquisition](acquire.py) · [Exact reader](read.py) · [Shorter job](../README.md)

## What the observers compare

Use the [same two-clock releases](../../../../independent_time/README.md). On bounded Level 202 the three readers from left to right are 65266, 65180 and 64128. Stop on a copy immediately after the service delivering the centre's kth primary receipt from 65157. Each reader then has k primary receipts. A companion payment in the kth primary intake gives one, absence gives zero. The next issue on the unmodified copy closes the intake. No common elapsed time is required.

Choose the left and centre readers, or the centre and right. Call their measured bits $x,y$ respectively. On odd k they are one for the opposite launch and zero for the first launch. On even k both complement. The [reader](read.py) checks these facts against the signed books before using the bits.

| Mounting | Readers compared | A | B | W |
|---|---|---:|---:|---:|
| Bounded Level 202 | Left and centre | 65266 | 65178 | 65173 |
| Bounded Level 202 | Centre and right | 65180 | 65158 | 65157 |
| Complete Level 5 | Left and centre | 1576 | 2032 | 1937 |
| Complete Level 5 | Centre and right | 2034 | 2046 | 2045 |

Hold ordinary service. Require exactly $p$ successful payments from A, four from B and eight from W. Each uses the sender's ordinary next door. All others can only receive. Count the new individual grants spent at A, B and W. Permissions, refusals and time spent waiting have no charge. The sender quotas stay fixed while the starting doors and hence the recipients can vary.

| A's quota | 00 | 01 | 10 | 11 | Equal pair, two appointments | Opposite pair, two appointments |
|---|---:|---:|---:|---:|---:|---:|
| 19 | 17 | 16 | 16 | 15 | 32 | 32 |
| **20** | **17** | **17** | **17** | **16** | **33** | **34** |
| 21 | 18 | 18 | 17 | 17 | 35 | 35 |

All 960 purchases attain these prices. There are 320 appointments per workload, including both reader pairs, all eight triples, two scans, six marks on Level 202 and four on Level 5. These are repeated comparisons on a selected preparation. The free histories and an order search informed the choice before the native purchases. The untouched copies reproduce the original free histories through clearance.

## How to buy at the minimum without knowing the bits

1. Ask A for its first $p-2$ payments. Then ask B for one and W for six.
2. Finish A, ask B for two more payments and ask W for its seventh.
3. Try W's eighth payment. If it succeeds, finish B. If W refuses, finish B first and retry W.

Except for the deferred eighth payment, add one grant at the sender after each refusal and retry immediately. The recorded jobs include every refusal, top-up and new entry at both ends. The laboratory supplies the stop and request policy.

For the middle workload A's first 18 payments cost $17-x$ grants and pay W six times. B's first payment makes seven. W's first six pay A twice and B twice. This funds the remaining two issues at A and leaves B able to finish its third. A's last two deliver one further payment to W exactly when $x=0$. Thus W can make its eighth payment before B's fourth when $x=0$. When $x=1$, B must go first and needs one grant if $y=0$. Its fourth payment lets W finish. The resulting bill is $17-xy$.

## Minimum for every workload

Let $(p,q,r)$ be any nonnegative quotas at A, B and W, and $M_{xy}$ the least total grant count. The following local data suffice. A and B have $1+x$ and $1+y$ spendable units. W has none. Only the following issues stay within the three workers, numbering each worker's first issue one.

* A pays W on issue $2+x$ and every third issue thereafter.
* B pays W on issue one and every third issue thereafter.
* W pays B on issue two and A on issue three, repeating this pattern every three.

These are the balances and doors recovered on every enrolled cut. A refusal changes neither. For each worker subtract its initial spendable amount and its incoming payments from its quota. The three deficits are

$$
a=p-1-x-\lfloor r/3\rfloor,\qquad
b=q-1-y-\lfloor(r+1)/3\rfloor,\qquad
w=r-\lfloor(p+1-x)/3\rfloor-\lfloor(q+2)/3\rfloor .
$$

Use $[u]_+=\max(u,0)$. At least $[a]_++[b]_++[w]_+$ grants are needed. If we prepay just these amounts, the final spendable balances would be $[-a]_+,[-b]_+,[-w]_+$. Call these the final remainders.

**Add one grant exactly when two workers with zero final remainder send their last payments to one another.** A worker with zero quota has no last payment.

To see necessity, whichever of the pair finishes first would subsequently receive a unit it could never spend. To see sufficiency, prepay the lower bounds and issue any affordable unfinished job until all are done or no such job exists. In the latter case every unfinished worker has zero spendable units. Their remaining payments can only preserve or reduce their aggregate balance, since finished workers send nothing further. Their prescribed final balances are nonnegative. Hence every remaining issue must stay among the unfinished workers, and all must have zero final remainder. Following the final payments must give a cycle. Here every cycle goes through W and has length two. One extra grant at W makes its final remainder positive and precludes every such obstruction. This proves the minimum over orders. An arbitrary order can cost more.

## Exactly when does the joint distinction survive?

The base sum separates into a function of $x$ and one of $y$. The question is when $M_{00}+M_{11}$ differs from $M_{01}+M_{10}$. A final A–W cycle only depends on $x$. A final B–W cycle requires $q\equiv1$ and $r\equiv2$ modulo three, with $b,w\ge0$. The two inequalities depend respectively on $y,x$. Both tests must change value to distinguish the sums.

Write $r=3d+2$. The B test changes only if $q=d+2$, since $b=q-d-2-y$. Thus $q=3n+1$ and $r=9n-1$ for an integer $n\ge1$. The W test then reads $\lfloor(p+1-x)/3\rfloor\le8n-2$. It changes only when $p=24n-4$. Conversely on this entire family

$$
(p,q,r)=(24n-4,3n+1,9n-1),\qquad M_{xy}=21n-4-xy.
$$

Indeed the base cost is $21n-4-x$ and only $x=1,y=0$ needs the extra grant. The total quota $36n-4$ first reaches this family at **32 payments**. The proof concerns the three workers, their cyclic contacts and the stated freedoms. It makes no minimality claim for other instruments.

The reader also checks all **7,140** workloads through 33 payments independently of the cycle argument. For a fixed order each worker needs the largest positive deficit encountered along the prefixes, or zero if none. To append a payment, take the componentwise maximum of the previous grant vector and the new deficits. Try every possible last worker. Discard a vector when another needs no more grants at any worker, since every extension preserves that comparison. This covers all orders. Only $(20,4,8)$ separates the two sums in this range.

## What the price measures

The equal-launch saving survives optimization. It is a resource for this finite task. The two-appointment totals compare costs on independent trials. On first/opposite launches, if $h$ adjacent reader pairs disagree, the combined minimum across both pairs and two appointments is $66+h$. A single affine conversion to energy would give equal energy steps. The [proposed massive waves](../../FIT.md) at $h=0,1,2$ have frequencies in ratio $1:5:7$ and unequal steps. A relation between a work bill and squared frequency alone cannot establish that the energy is proportional to frequency. The [1, 9, 17 fit](../../page_sum/README.md) instead has equal frequency steps and the same sampled signs. The energy of a freely propagating excitation remains to be identified independently.

Across [all 64 settings](forecast/README.md), subtract from 68 one grant for each arm and appointment with both a near primary payment from the companion and a far intervening one. Two blanks and two double launches each cost 34 per arm over two appointments. At a fixed combined bill of 68, the [short job](forecast/transfer/balance/ten/README.md) costs anywhere from 8 through 12.

Run **python3 -IBS read.py** here for the signed records and exhaustive comparison. Run **python3 -IB acquire.py** with the native dependencies to repeat the purchases byte for byte.
