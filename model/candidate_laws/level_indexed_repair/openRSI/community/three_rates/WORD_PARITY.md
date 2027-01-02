# An exact three-copy threshold when word parity is fixed

**2a · [PC-004369](https://openrsi.foundation/openrsi-physics/commons/p/PC-004369/) · [Integer check](word_parity.py) · [Extra transports](fourth.json.gz)**

For two indices a word is a pair of signs and its **parity** is their product. In [Titov's experiment](../feedback/THREE_TEST.md#one-copy-and-the-two-copy-lower-bound), suppose that within each deterministic Bob policy, on each copy, every submitted word has the same parity. The word can switch to its negative depending on any earlier calls. The common parity can depend on the copy and Bob's external setting.

For this entire class on at most three copies the threshold is exactly the one found by the [paired Bell test](PAIRED_SCORE.md):
$$
 3P-2P^2+2P^3=79/64,\qquad 0.4937344941<P<0.4937344942 .
$$
Through $P$ every allowed test in the class has an ordinary Bell model, with unrestricted Alice and arbitrary adaptive ordering. Above $P$ the paired test violates with a single word per copy per setting. Thus allowing adaptive sign reversals cannot lower the threshold.

In fact only some words need to obey the parity condition. At a given word submission, prescribe success there and list the indices Bob could still ask on that copy over all possible continuations of that history. **Ignore this submission if only one index remains possible.** Impose the parity condition on just the remaining submissions on each copy. The same exact threshold holds.

If one copy can use both parities even after this restriction, and the other two still satisfy it, the guaranteed rate is at least $0.4874384688$. So a two-index violation at or below that rate would require **two distinct copies in the same policy**, each with submissions of opposite parities at which both indices are still possible. The first word receiver already has a fixed word. The [call order](ORDER_CASES.md) and [unequal flag laws](UNEQUAL_FLAGS.md) below cover those remaining policies through the lower rate as well. These results narrow where to look inside the [open interval for unrestricted policies](SWITCHES.md). They concern supplied input probabilities and ordinary Bell models that know Bob's policy. They leave the unrestricted three-copy threshold, the all-copy question and microscopic realization open.

## What the observers compare

Use the [preparation reduction and scalar compression](COMPRESSED.md). After conditioning on the pre-setting transcript and local coins, fix the resulting Bob policy on the untouched copies for each external setting. Apply the condition above to each such policy. Append unused word calls with fixed words. At each submission pad a skipped sign by an index already reachable there after success, choosing arbitrarily if none is reachable. This preserves every forced index. If fewer than three copies remain, use the [two-copy rule](../feedback/THREE_TEST.md#one-copy-and-the-two-copy-lower-bound).

Alice asks for index $i$ and bit $d$. Bob submits a word $y$, gets a success flag and later asks index $j$. On success he gets a fair sign $z$. Failure returns a dummy. Given his path, Alice's answer is $z y_j^d$ on a successful match and fair otherwise, independently on each copy. This joint law at any one question per copy also fixes each adaptive Alice path.

Share independent fair signs $U_c,R_c$ per copy and $V_{ci},D_{ci}$ per copy and index. Alice answers $V_{ci}U_c(D_{ci}R_c)^d$. For fixed $D,V$ and prescribed flags and compressed signs $u_c$, replay the policy with physical signs $z_c=V_{cj}u_c$. The required scalar demand on a success is $m_c=D_{cj}y_{c,j}$. A transport couples the uniform scalar tables to the compressed records with the prescribed masses. It enforces $U_c=u_c,R_c=m_c$ at successes, and makes any one of $U_c,U_cR_c$ per failed slot independently fair given the record.

We will select flag laws depending on $D$ but independently of $V$. For each fixed physical path the record mass under each law depends only on its flags and sign count. Thus the masks $V$ stay uniform given this path and $D$. This gives the physical readings, including independent fair signs at mismatches, by the [compression argument](COMPRESSED.md#removing-the-indices-from-the-finite-check). The shared table law is the same for every policy.

## A half-success copy chosen from the masks

At a word submission on copy $c$ write $I$ for the indices reachable after success there. Call $D_c$ eligible if at **every** such submission on $c$,
$$
 D_{ci} y_i\quad\text{is constant for } i\in I.
$$
Use all physical continuation paths to determine $I$, independently of the masks. The constant may change from one submission to another. With two indices a two-choice submission imposes exactly $D_{c1}D_{c2}=y_1 y_2$. The probability $s_c$ of eligibility is therefore one if all choices are forced, one half if a single parity is required, and zero if both are required. The three events are independent.

When at least one copy is eligible, select the first such copy in a fixed order. That copy can answer its flag **at word submission**. Succeed exactly when $R_c$ equals the constant at the actual submission, and on success return $U_c$ as compressed sign at the later question. This works even when earlier signs change the submitted word. Every possible later question on that branch has the required demand.

To verify the joint law, fix the selected copy's scalar table and the masks first. This leaves a policy on the other two copies. Simulate it at half success by the two-copy rule. On any prescribed full path the remaining compressed record has the same product mass for every table of the selected copy consistent with that path. Its failed readings are independently fair at every such table. On integrating over that table the selected successful sign contributes $1/4$ and a failure contributes $1/2$. In the latter case $U_c$ is unused and fair, also conditional on $R_c$. This proves the half-success product H on the selected event.

The probability available for H is
$$
 h_0=1-\prod_c (1-s_c).
$$
It is at least $7/8$ with the parity condition on all three copies, and at least $3/4$ with the condition on two. More generally with any finite alphabet, $s_c$ is the proportion of sign masks satisfying the displayed test. The same proof applies. For example, if only one pair of indices ever remains possible at a non-forced submission on each copy and each such pair requires just one parity, the $7/8$ bound and the exact threshold extend to those policies on larger alphabets. The two-index violation embeds by using that pair.

## A fourth universal flag law

Use the laws B1 and B3 from [the decreasing-law argument](FLAG_LAWS.md) and a new law B4. Entries are masses per subset of successful copies, before division. All signs are independent fair conditional on the subset.

| Law | Empty | Singleton | Pair | Full | Divide by |
|---|---:|---:|---:|---:|---:|
| H | 1 | 1 | 1 | 1 | 8 |
| B1 | 4 | 3 | 3 | 2 | 24 |
| B3 | 202 | 159 | 138 | 107 | 1200 |
| B4 | 35 | 30 | 24 | 19 | 216 |

Every compressed list supports B4. It is decreasing by inclusion, so the [deletion and insertion proof](FLAG_LAWS.md#a-closure-property-of-insertion-and-deletion) handles the reducible lists. For the other 4,142 representatives the [new integer certificates](fourth.json.gz) give a transport for each list. The [earlier enumeration](COMPRESSED.md#exhaustion-and-integer-replay) exhausts even the sign trees chosen independently on the different success sets.

The arithmetic reason for this law is visible in the three entries $x,y,z$ equal to eight times the mass per singleton, pair and full set. The [first dual witness](FLAG_LAWS.md#the-rates-and-the-limit-of-this-construction) gives $3x+4y+3z\le9$ for a universal law. B1, B3 and B4 all attain nine. B4 reaches $x=10/9$ while preserving $x+y=2$. The earlier B laws alone did not reach far enough on this face.

## Recover the product distribution

Fix any $3/4\le h\le h_0$ and let $p$ solve
$$
 8p(3-2p+2p^2)=9+h.
$$
The left side is strictly increasing and equals ten at $1/2$. Put $t=1-2p$. The unconditional weights on H, B1, B3, B4 respectively are
$$
 h,\qquad t(1-39t+11t^2),\qquad 100t^2,\qquad 9t(1-7t-t^2).
$$
They sum to one by $h=1-10t+2t^2-2t^3$. Substitution of $19/39$ in the rate equation gives a left side below $9+3/4$, so $0\le t<1/39$ and all weights are nonnegative. Thin the eligible event to mass $h$ with a private coin. Use the universal laws on the remainder in the stated proportions.

For the mixture $x=1+t-t^2-t^3=8p(1-p)^2$ and $x+y=2-2t^2=8p(1-p)$. Since $3x+4y+3z=10h+9(1-h)$, the defining equation gives $z=8p^3$. Normalization gives the empty mass. Thus the mixture reproduces the full product experiment. At $h=7/8$ the right side is $79/8$, exactly eight times the paired score bound. At $h=3/4$ it is $39/4$, giving $0.4874384688<p<0.4874384689$.

To use a smaller rate, independently activate each copy with probability equal to the desired rate divided by $p$. Force failures on inactive copies with unused tables. When all three are active use the result above. On every proper active subset run the two-copy rule at the upper rate $p$ with those forced outcomes. For a target rate $q$ and a particular signed path with $s$ successes, each success contributes $(q/p)p/2$ and each failure contributes $1-q/p+(q/p)(1-p)$. Thus its mass is $(q/2)^s(1-q)^{3-s}$ even when forcing outcomes changes later calls. The simulator can sample the full path given Bob's setting and policy. The conclusion is ordinary Bell locality.

## Replay

Run `python3 -IBS word_parity.py` beside [fourth.json.gz](fourth.json.gz). The rows are in the earlier representative order. Each has the two list indices followed by a positive integer multiplier $L$ and the [152 integer entries](COMPRESSED.md#exhaustion-and-integer-replay). Each table has $216L$ units and a record with $f$ failures has $8L\,2^f$ times its subset weight in the table above. The verifier checks table totals, demands and every failed-slot product, including all failures. It checks the cubic identities at four points, the rate brackets and controls on sign reversal, forced questions and opposite parities.

Run [flag_laws.py](flag_laws.py) for the previous B1 and B3 certificates and [paired_score.py](paired_score.py) for the matching violation. The [optional search](find_fourth.py) can regenerate just the new witnesses with `python3 -B find_fourth.py NEW.json.gz`. It requires NumPy and SciPy. No solver enters the verification.
