# Two changes at A give the same interval at D

**Level-indexed repair v0.1 · 2a and 2b.** A and D can have the same records through their first responses even when D received its three payments in different visits. Under a repeatability assumption, changing the preparation shortens each of A's first two gaps by D's original **second gap**. Removing every match involving D's first response preserves that conclusion. D's first gap needs a stronger assumption. The final law remains open.

[Plan](MATCH_PLAN.md) · [Earlier wait](README.md) · [Native releases](acquire.py) · [Books](matched.json.gz) · [Reader](read.py) · [Signed sums](contrast.json.gz)

## 2a · What the two observers miss

Use the [same five roles and addresses](PLAN.md) on the complete Level 5 sphere and both bounded Level 202 patches. Start D empty. Install receiving priority A, C, Q at D on both arms. Leave A's hand unchanged. Keep C and Q as before on arm 0. Aim both at D for their first payments on arm 1. In the controls reverse priority at every receiver. All twelve releases settled.

On each mount A's first two receipts and two payments are identical across the two arms under the installed priority. D reads the same five entries **35 4 5 32 33**, including marks. Reversing priority leaves A first at D on arm 0 and puts A last on arm 1. As in the [earlier comparison](README.md), this distinguishes two receiving visits from one. The senders' own books give the following checks.

| Arm | A pays D in response | C and Q pay D in response | Reversed order at D |
|---|---:|---:|---|
| 0, original | 1 | 2 | A Q C |
| 1, aimed | 1 | 1 | Q C A |

Thus no function of just those two original-priority prefixes can always tell which arm ran. The comparison uses the registered preparations. A and D do not read a second release inside their own release.

## 2b · Compare changes without using D's first response

Use [the 41 books and response dates](README.md). Write $G^a_{u,i}=B^a(u,i+1)-B^a(u,i)$ for a gap on arm $a$. Keep separate dates for each arm. Assume a positive response duration repeats across matches with the same directed contact, unordered receiver payer set and two flags. Each endpoint can distinguish its own first response from later ones. Discard opening payments. **Remove every match touching D's first response in both arms.**

At 24 intakes the remaining matches already imply on every mount

$$
G^0_{A,1}-G^1_{A,1}=G^0_{D,2}=G^0_{A,2}-G^1_{A,2}>0 .
$$

This is D's **second** gap, between responses two and three on the original arm. The [reader](read.py) checks both equalities by integer elimination. The strict positive assignment below fits the retained matches as well. This comparison was found after inspecting the records.

### Four observers suffice for a shorter check

One gap at A on the original arm spans two gaps there on the aimed arm. This needs just three intakes at four sites. Call the three other observers X, M and N. Their Level 5 addresses are 1576, 1641 and 1646. On the patches they are 65266, 65277 and 65278.

On each arm add the durations along this chain of response numbers.

$$
 A_1\to X_1\to M_2\to N_2\to M_3\to X_3 .
$$

Subtract the duration of the direct payment into the same $X_3$ from $A_2$ on the original arm or $A_3$ on the aimed arm. The result is a gap at A. Each of the six terms has a matching duration class across arms. Thus $G^0_{A,1}=G^1_{A,1}+G^1_{A,2}$. The directed links need not have equal lengths. The argument does require transfer of the six durations. In particular it treats A's second and third responses alike on the direct match. An error of at most $\epsilon$ in each of the twelve equations allows at most $12\epsilon$ discrepancy.

### Why the first gap is different

If a duration can depend on both flags, the [integer dates](receiver.json.gz) give each class one positive duration on **all** matches through 40 intakes, including the first A payment into D. The reader checks strict order and all matches except opening groups. The first three dates of A are $(2,11,19)$ and $(2,7,11)$ on the two arms. D has $(6,12,16)$ on both. Both A differences are four. D's first gap is six and its second is four. The excess on the first A payment into D is zero. Multiply all dates by ten to leave room for the within-group entries as in the [positive realization](README.md).

## What follows under stronger assumptions

Now disallow a separate first-intake delay at the receiver. Omit every opening payment and just the first A to D match on arm 0. Retain its counterpart on arm 1. Share durations across arms by directed contact and unordered payer set at the receiver, with the sender flags below. The equations imply $G^0_{U,1}=G^1_{U,1}=T>0$.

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

Thus the sender flag alone cannot account for every match with zero excess. This conclusion needs transfer across the first and later receiver intakes. The two-flag example above shows how it can fail. No minimum size in seconds follows.

## Two exact checks of the first-gap comparison

The [reader](read.py) eliminates the unknown dates and durations by integer operations. A separate check verifies two signed sums on each mount without that elimination. Each [certificate](contrast.json.gz) lists arm, sender, sending group, receiver, receiving intake, numerator and denominator. For each match multiply the difference of response dates minus its duration by that rational coefficient. All duration coefficients cancel. The six remaining date coefficients are exactly those of one displayed gap contrast minus D's first gap. Neither sum uses the omitted match.

If every retained equation has error at most $\epsilon$, the triangle inequality bounds each gap identity's error by the sum of absolute coefficients times $\epsilon$. The sphere sums are 140 and $1606/13$. The patch sums are $7543/94$ and $24988/303$. No detector precision is presumed. To infer a positive change with nonzero error, the lower bound on D's gap must exceed the corresponding allowance.

Run `python -IBS read.py` here for both comparisons. Use `python -IB acquire.py --paired` for a fresh native replay. The keys in the extra archive give level, scan, priority, zero resident and arm. Its decompressed SHA-256 is `1bdfbce995d04ce2c5b28b1e44a8c30ae6ebdc8c35a52b1c908769d795227334`. The comparison establishes a conditional relative interval. Independent calibration of the repeated durations and proper time remains open.
