# What the unrecorded index on a failure can change

**2a · [PC-004369](https://openrsi.foundation/openrsi-physics/commons/p/PC-004369/) · [Insertion and experiment](INSERTION.md) · [Exact checks](cylinders.py)**

For the perfect-word experiment, a five-copy Bob policy passes the test below and has **no first pivot** for either [Zhang and Cui's elimination](https://github.com/DelicateNorman/pc-4369-feedback/blob/45f7e0283404c47f615bc596451771ec5b847501/submission/proof.md) or insertion. The example needs different demands at the same index. With compatible demands, this test always implies insertion, and the converse already fails on two copies. We compare sufficient certificates on the specified lists of labels. This leaves unrestricted operational locality open.

## Assigning tables to records

Use the preparation reduction, complete prescriptions and independent Alice tables of [the insertion argument](INSERTION.md). Code failure as $z_h=0$, success as $z_h=\pm1$. For each record, retain the effective label $(j,\xi)$ of each success. Supply one label for each failure, allowed to depend on the whole record. This auxiliary choice is internal to Bob's Bell simulation. It does not assert that a failed copy returned another measurement.

A record's cylinder is the set of Alice tables obeying the following restrictions, one per copy.

- On success require $R_{hj}=\xi$ and $U_{hj}=z_h$.
- On failure require $R_{hj}=-\xi$.

**Test at $p=1/2$.** Check that distinct cylinders are disjoint. A cylinder with $s$ successes on $n$ copies has probability $2^{-n-s}$. These probabilities sum to one. Bob can therefore return the unique covering record. Conditional on that record the tables on different copies stay independent. At a matching success Alice gets $U_{hj}R_{hj}^b=z_h\xi^b$. All other answers have a fresh fair mask. This proves the full joint law for every vector of Alice settings, hence also every adaptive path. The same prior works for all certified Bob settings.

**Which word can a failure use?** Even if the demands change across records, the auxiliary sign must equal the word Bob actually submitted at that index. For a proof, follow the executable policy one call at a time. Assume the assertion holds for previous flags. For the prescribed prefix fix all entries of $R$ on each opened copy to its submitted word on success and its opposite on failure. For each successful sign already obtained fix all entries of its $U$ to that sign. Every cylinder extending the prefix gains a factor two in conditional probability per recorded flag or successful sign, since the corresponding constrained bit now holds surely. Other constraints are on independent bits. Thus the extending cylinders fill the restricted space, since the prefix probability is $2^{-m}$ for $m$ such calls.

At the next flag, additionally fix the new copy's $R$ to the submitted word. Success extensions double once more and alone fill this restricted space. Every failure extension must be excluded by this last restriction, which forces its auxiliary demand to agree with the submitted word at its chosen index. This proves the induction, including adaptive call orders.

## Compatible demands

Suppose a fixed word $y_h$ per copy agrees with every **successful** demand on that copy across all records. Normalize it to all positive signs by multiplying each $R_{hj}$ by $y_{hj}$.

**First, every failure must require $R_{hj}=-1$ in these coordinates.** Induct on the number of failures. If any failed slots instead require $+1$, promote all such slots to success with arbitrary signs, keeping the other answers fixed. In the new record the fewer remaining failures all require $-1$ by induction. The cylinders intersect. At any common success the recorded signs are identical, so equal indices impose the same $R,U$ values and distinct indices constrain independent entries. A promoted slot requires $+1$ on both sides if the indices agree, with $U$ free on the failure side. Remaining failures require $-1$ on both sides wherever the indices agree. This contradicts disjointness.

**Next, the failure index at $h$ is forced.** Compare with promoting just $h$, keeping every other sign and failure fixed. All other slots are compatible by the same argument. Therefore disjointness requires the failed index to be the successful one, which must agree for both possible promoted signs. This last observation applies to abstract disjoint lists too, without assuming their executability.

**Consequently every insertion order works.** Freeze any one table at $h$. A frozen coin forcing failure in the insertion test is covered too, by taking all the normalized relative signs at that copy negative. For every prescription on the other copies, the three possible extensions at $h$ use the same index. Exactly one survives, given by the insertion rule. Project away $h$ on this slice. The remaining cylinders still partition the remaining tables and still have compatible demands. The two observations therefore repeat, including independence of each successful label from its own sign. In particular the altered three-cycle in [the insertion control](INSERTION.md) admits no disjoint cylinders of this form.

Conversely, take two copies with positive words, requesting index 0 on singleton successes and index 1 on joint success. Insertion succeeds since no label depends on any sign. But the all-failure cylinder must require mismatches at index 0 on both copies. It overlaps the all-positive-success cylinder using index 1 on both.

## A policy outside both recursive tests

Use copies 0 through 4 and indices 0 and 1. Write $H_i=[z_i\ne0]$. Ask the first three flags with positive words. For $i=0,1,2$ let $E_i$ require $H_{i+1}=0,H_{i+2}=1$, reducing these two subscripts modulo three. These disjoint edges of the three-bit cube cover all vertices except $000,111$. On either exception use positive words and index 0 throughout.

On $E_i$ let $a=i$ and take $b$ from $(3,4,3)$ in order of $i$. Let $c$ be the other member of $\{3,4\}$. The two copies defining $E_i$ use index 0. Bob proceeds as follows.

1. Obtain $H_b$ with a positive word. On $c$ request $y_c=((-1)^{H_a\oplus H_b},+1)$ and get $H_c$. Use index 0 there.
2. Put $v=H_c\oplus H_a\oplus H_b$. If $v=0$, ask $a$ at index 0 and then $b$ at index $[z_a\ne-1]$. If $v=1$, interchange $a$ and $b$. A failure supplies the code zero for these choices.

Use those same indices and words on failures in the cylinders. All choices in the actual policy obey Bob's order of calls.

**Disjointness.** First evaluate the first three tables provisionally at index 0 with positive words. These provisional flags identify the edge or exceptional vertex. Membership of $E_i$ uses only the two fixed controls, so it cannot change when the free flag $H_a$ is recomputed. On an edge the restriction at $c$, whether successful or failed, is exactly

$$
  v=[R_{c0}=+1].
$$

Thus the table fixes the order of $a,b$ before either is evaluated. That order determines both replies uniquely, then the actual flag of $c$ follows by parity and its successful sign by $U_{c0}$. This recovers a unique full record from every table. The computation is a Bell simulation of an entire local record.

**Why neither pivot exists.** On each edge the two active copies can each steer the other's index with their sign, depending on $v$. These pairs cover all five copies. Thus no sign is harmless in the sense of Zhang and Cui §3.

For insertion choose any candidate $h$ and an edge where it is one of $a,b$. Call the other copy $g$. Prescribe both successful and choose $H_c$ so $h$ is asked second. This gives $H_c=0$ for $h=b$ and $H_c=1$ for $h=a$. Freeze $R_h=(+1,-1)$ and both masks positive. When $z_g=-1$ the proposed index of $h$ is 0, it succeeds, and $g$ uses 0. When $z_g=+1$ the proposed index of $h$ is 1, it fails, and $v$ reverses. The failed $h$ now supplies zero to the index choice at $g$, which becomes 1. The edge is unchanged. The reduced label of $g$ depends on its own sign for every candidate first insertion.

**Lower rates for this policy.** Mark copies independently with probability $2p$ and freeze the marks. Unmarked copies are forced failures, marked copies have rate $1/2$. This gives the desired experiment on averaging, including fair Alice readings on the forced failures. Compute provisional control flags with this convention. On each edge only its two controls were conditioned on. If $c$ is marked, the same calculation of $v$ works and unmarked members of the pair simply answer zero with no table constraint. If $c$ is unmarked, set $H_c=0$. The remaining two-copy policy on $a,b$ has the ordinary local simulation of Zhang and Cui §3 with the same independent Alice prior, also when one or both copies have rate zero. Thus this example works at all $p\le1/2$. The cylinder criterion itself was stated only at $1/2$.

Run `python3 -IBS cylinders.py`. The 243 cylinders have 29,403 disjoint pairs and cover 1,048,576 tables. The program checks both pivot obstructions. Replacing every auxiliary failed label by its provisional-success label creates 288 overlapping pairs. This is the step where changing word demands matters.
