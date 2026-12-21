# Can the clocks at 0 and 6 predict which way work will move?

**The clocks predict 50.29% toward the source. Of 473,700 actual
payments for which either home could pay, 50.37% went toward it.**
Reversing the source reverses the preferred direction on the same
contact. The comparison uses the [Duet Race law](README.md) with
booked contacts on L0. The final law is open.

Counting all payments gives a different result. Including cases
where only one direction could pay, there were 240 more transfers
away than toward. This experiment distinguishes a preference at
a funded contact from a sustained flow.

[Preparation](star.py) · [Records](star.gz) · [Calculation](gradient.py)
· [Counts and scores](gradient.json) · [Checks](test_race.py)

## 1 · Three signed records at a common endpoint

Run 256 fresh Duet Race spheres. Each has 20 homes. Use 0 and 6
as the common comparison pair. Choose the centre $h$, other
endpoint $k$, and two more neighbours $u,v$ as follows.

| Centre | Other endpoint | $u$ | $v$ |
| --- | --- | --- | --- |
| 0 | 6 | 1 | 4 |
| 6 | 0 | 15 | 16 |

Give $h,v$ the same sign and $k,u$ the opposite sign. All others
are single. Give $h,k,u,v$ reserves 10, 16, 12, 15 in halves, the
others six. Put the ground hand at $v$, either ground or upper
at $k$, the upper hand elsewhere. Cross centre, sign and hand in
that order from the low bits of the start index. Book the strict
comparison on $h,u$, bring the sign from $v$ to $h$, then cancel
on $h,k$. Keep all waits. Every split is funded.

Four signed loads disappear. Each of three edges carries a unit
writing. The total reserve therefore increases by two halves.
All faces have absolute contrast at most two and the hands at
the new singles have undergone both detectors. Require settlement,
consent and publication. As in the [one-edge panel](README.md),
the published clock memories come only from the incident signed
receipts and five exchanges.

### A prediction before the larger release

For adjacency $A$ put $B=\sum_{s=0}^4 A^s/4^{s+1}$. In the first
panel the unit on 0–1 gives memory difference
$\Delta=.3955078125-.1103515625$. Here the edge $h,k$ contributes
equally to both endpoint memories by reflection. Each of $h,u$
and $h,v$ contributes exactly $\Delta$ to the difference by the
contact symmetry. The [walk count](gradient.py) checks these
three equalities for both placements.

The payment odds toward the centre are the ratio of the two
clock factors. Thus **the log odds double** when going from one
edge to three. If $p$ was the probability on the first geometry,
predict

$$
p'=\frac{p^2}{p^2+(1-p)^2}.
$$

The first clock estimate gives .50288. Using the specified rule
instead gives $(1+\exp(-2\Delta/32))^{-1}=.50446$. Counting
three equal contributions without subtracting the common edge
would give .50668.

## 2a · Which movements count?

Use 2,048 joint approvals on the same pair on each start.
Keep all attempts including waits and empty responses. Just
before each comparison, check whether **both** homes have a
spare half. On these comparisons every approval pays. Score
toward if the half arrives at $h$ and away otherwise. This
selection uses no answer on the current comparison.

| Centre | Away | Toward | Fraction toward |
| --- | ---: | ---: | ---: |
| 0 | 117,366 | 119,129 | .50373 |
| 6 | 117,725 | 119,480 | .50370 |
| Both | 235,091 | 238,609 | .50371 |

Both initial hands at the other endpoint give the same preferred
direction in aggregate. The fractions are .50440 for ground and
.50303 for upper. The two sign orientations give .50313 and
.50429. These overlapping splits are checks on the predicted sign.
The common probability across preparations follows from the
[conditional calculation](README.md). These samples alone cannot prove
invariance to detector choice.

### How much does the source matter?

For any fixed probability $p$ use the log score against fair odds,

$$
L(p)=238609\log(2p)+235091\log(2-2p).
$$

The independent clock forecast gains 12.40, the specified
two-contribution forecast gains 12.54 and the three-contribution
alternative gains 4.71. The first two predict the data comparably
well. Tripling the log odds loses 7.83 against the specified rule.

The total number of funded comparisons depends on earlier answers.
For a proposed common conditional probability $q$ multiply the
likelihood ratios of the specified rule to $q$ only on the
eligible comparisons. Each multiplier has conditional mean one
under $q$ before the comparison, and skipped comparisons have
multiplier one. At the fixed total of 524,288 approvals, retain
$L(q)\ge L(p_{\rm rule})-\log(100)$. This gives a 99% interval
[.50138, .50604] without conditioning on a fixed funded count.
The rule parameter here was computed from the **first** source
and the known graph. No detector choice or split was fitted on
the reversal data.

Inverting the direction odds under this rule gives
$32\log(q/(1-q))$ for the memory difference. The estimate is
.4753 with interval [.1775,.7731]. The independent work
calculation gives .5703125. Distinct source layouts can have the
same difference. The inverse gives neither the total mass nor
an absolute potential.

## 2b · Payment balance on a shared clock

The 1,214,666 questions include all retries. Of the 524,288
approvals, 260,252 selected a donor at the centre and 264,036
at the other home. Of these, 10,680 and 14,704 respectively
found the donor empty. Thus the full paid totals are 249,572
away and 249,332 toward. The imbalance over any run is just the
change of the centre's holding, bounded by the initial supply.
Detailed balance permits the measured bias in the interior while
preventing a persistent current.

The direction effect comes from a stated difference in how the
two roles consult the posted work. No body traverses a calibrated
distance here. The event count is shared by the two homes. It
provides no independent conversion of either home clock to proper
time. A local exchange with memory remains a complete explanation
of this result.

## Replay

Use seeds [202612218,6,i] for $0\le i<256$. The uncompressed
JSON SHA-256 is
`015dee62bc37d868e989ef4c5f6721c328ef86cb16732d07df455722bfccfe78`.

~~~sh
python -B -m model.candidate_laws.duet_race.star 8
python -B -m model.candidate_laws.duet_race.gradient
~~~
