# Two changes at A give the same interval at D

**Level-indexed repair v0.1 · 2a and 2b.** A and D can have the same records through their first responses even when D received its three payments in different visits. Other observers distinguish the preparations. Under a repeatability assumption, changing the preparation shortens each of A's first two gaps by exactly D's original first gap. The lengths of those gaps in U intervals remain free. The final law remains open.

[Plan](MATCH_PLAN.md) · [Earlier wait](README.md) · [Native releases](acquire.py) · [Books](matched.json.gz) · [Reader](read.py) · [Signed sums](contrast.json.gz)

## 2a · What the two observers miss

Use the [same five roles and addresses](PLAN.md) on the complete Level 5 sphere and both bounded Level 202 patches. Start D empty. Install receiving priority A, C, Q at D on both arms. Leave A's hand unchanged. Keep C and Q as before on arm 0. Aim both at D for their first payments on arm 1. In the controls reverse priority at every receiver. All twelve releases settled.

On each mount A's first two receipts and two payments are identical across the two arms under the installed priority. D reads the same five entries **35 4 5 32 33**, including marks. Reversing priority leaves A first at D on arm 0 and puts A last on arm 1. As in the [earlier comparison](README.md), this distinguishes two receiving visits from one. The senders' own books give the following checks.

| Arm | A pays D in response | C and Q pay D in response | Reversed order at D |
|---|---:|---:|---|
| 0, original | 1 | 2 | A Q C |
| 1, aimed | 1 | 1 | Q C A |

Thus no function of just those two original-priority prefixes can always tell which arm ran. The comparison uses the registered preparations. A and D do not read a second release inside their own release.

## 2b · Compare changes in the gaps

Use [the 41 books and response dates](README.md). Omit every opening payment and the first A to D match on arm 0. Retain its counterpart on arm 1. Assume positive durations repeat for each directed contact with the same unordered set of payers at the receiver. Give each arm its own dates and share only the duration parameters. Write $G^a_{u,i}=B^a(u,i+1)-B^a(u,i)$ for a gap on arm $a$. The equations imply $G^0_{U,1}=G^1_{U,1}=T>0$.

First allow a special duration on A to D when A makes its first response. At 40 intakes, the omitted match has excess $T$. A's first two gaps are each $2T$ before aiming and $T$ after it. This targets the [specific alternative](README.md#which-assumption-does-the-work) that fitted the earlier comparison. On Level 5 these statements already follow at 24 intakes. On both patches they remain free at 24.

Now allow **every sender on every contact** a distinct duration for its first response, still conditioned on the receiver's payer set. The prediction of one U interval for the excess and the individual predictions in U units all lose their force, even at 40. Two differences survive. This comparison was found after examining the records.

$$
G^0_{A,1}-G^1_{A,1}=G^0_{D,1}
=G^0_{A,2}-G^1_{A,2}>0 .
$$

On both patches the equalities follow at 40 intakes and remain free at 24. On the sphere both follow at 24. The strict positive dates from the [first comparison](README.md) work here too. This makes the equalities meaningful and lets a sufficiently small perturbation along a free direction preserve order.

**Why even the sign of the excess matters.** A pays D in its second response on arm 0, into D's second intake. On arm 1 D pays A in its first response, into A's second intake. Call the two retained durations $p=B^0(D,2)-B^0(A,2)$ and $q=B^1(A,2)-B^1(D,1)$. Since A's two first payments to D have identical duration classes across arms, the excess on the omitted match is

$$
r=[B^0(D,1)-B^0(A,1)]-[B^1(D,1)-B^1(A,1)]
=p+q+G^0_{A,1}-G^1_{A,1}-G^0_{D,1}=p+q>0 .
$$

Thus even the larger class cannot account for every match with zero excess. This says nothing about a minimum size in seconds. A duration depending on more history or on the preparation itself need not obey these equations.

## Two exact checks

The [reader](read.py) eliminates the unknown dates and durations by integer operations. A separate check verifies two signed sums on each mount without that elimination. Each [certificate](contrast.json.gz) lists arm, sender, sending group, receiver, receiving intake, numerator and denominator. For each match multiply the difference of response dates minus its duration by that rational coefficient. All duration coefficients cancel. The six remaining date coefficients are exactly those of one displayed gap contrast minus D's first gap. Neither sum uses the omitted match.

If every retained equation has error at most $\epsilon$, the triangle inequality bounds each gap identity's error by the sum of absolute coefficients times $\epsilon$. The sphere sums are 140 and $1606/13$. The patch sums are $7543/94$ and $24988/303$. No detector precision is presumed. To infer a positive change with nonzero error, the lower bound on D's gap must exceed the corresponding allowance.

Run `python -IBS read.py` here for both comparisons. Use `python -IB acquire.py --paired` for a fresh native replay. The keys in the extra archive give level, scan, priority, zero resident and arm. Its decompressed SHA-256 is `1bdfbce995d04ce2c5b28b1e44a8c30ae6ebdc8c35a52b1c908769d795227334`. The comparison establishes a conditional relative interval. Independent calibration of the repeated durations and proper time remains open.
