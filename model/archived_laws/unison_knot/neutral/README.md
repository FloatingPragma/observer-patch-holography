# Two remote turns predict a second detector

**At the same charge transfer and local scalar readings, changing
a remote port changed what observers 3 and 9 saw.** Using one
detector at 3, observer 0 predicted sixteen probability intervals
at 9. Both detectors respond to how the same link rotates a hand.
Their readings leave more than one possible energy for that link.

[Plan](PLAN.md) · [Run](acquire.py) · [Deliveries](deliveries.npz) ·
[Seals](receipts.json.gz) · [Reader](read.py) · [Results](read.json) ·
[Energy bounds](BOUNDS.md) · [Tests](test_neutral.py)

## 1 · Which records stayed fixed?

We ran the [Knot law](../law.py) through consent on 2,848 complete
L0 spheres, 5,696 active writes. Opposite service reproduced every run.
All twenty observers received the same active records on each sphere.
We repeated a controlled opening on 202612593. Fresh runs used the
same fixed adjustments to first closing meters after pilots showed
that changing the drive could change the appointments. Every scored
run enters the result. These tests say how the prepared crossing
behaves. They give no rate of spontaneous occurrence.

The two offers on ring 0 and ring 7 turn their respective loops
by $-z$ and $+z$. Each choice of p or q selects one of two edges
and hence its port. Neither edge touches 2 or 3.

| Port | p on ring 0 | q on ring 7 |
|---|---|---|
| 1 | 0–1 | 8–18 |
| 5 | 0–4 | 9–18 |

The [traveller from 15](../payment.py) reaches 1 after 0–1. The
traveller from 8 has already left when 8 meets 18. Neither meets
a launch turn. At the second write the first goes through 2–3
to 3. The other traverses the same link backwards and goes on
through 2–9 to 9. Each origin advances $\pi/(6\ln3)$ per active
write. The two reads are on the same write. The inference from
3 to 9 tests a withheld record after delivery. It implies no
causal influence of the sign at 3 on the sign at 9.

At fixed q, angle and common meter errors, compare p = q with
p different from q. All first signs, both appointment lists and
all load words agree. The largest difference in first offers and
closes incident to 2 or 3, first traces of their four rings and
the next opening offers at 2–3 is $3.0\times10^{-15}$. Remote
offers and other loop records can distinguish the two preparations.

## 2a · A prediction for the other traveller

Write $H_p=P_p-Q_p$ for the [two port projectors](../../chime/ports.py).
The first transfer on 2–3 is zero. The [loop derivative](../../unison_loom/ACTION.md)
gives $\eta=2\sin(z)/5$ and an electric increment $iG$ with
$G=\eta(H_p-H_q)$. The traces within both blocks vanish. Thus
the charged part cancels even when the whole rotation survives.
The next transfer is one. Write $U=\exp(iG/3)$. The hand at 3
sees U. The hand at 9 sees $VU^\dagger$ with $V=\exp(i\eta H_q/3)$
from 2–9. The exponent uses the calibrated link step of 1/3.

At 3 take the twice advanced doublet input D and $A=Q_5-Q_1$.
Project onto $(D+iF)/\sqrt2$ where F is the normalized part of AD
orthogonal to D. At 9 use the triplet T and $P_1-P_5$ in the same
recipe. Each block has weight one half. No sign at 12 or elsewhere
is selected. With $d=\|AD\|$ and $a=|\langle F,AD\rangle|$,
$A^2=d^2 I$ on the doublet, so

$$
P_3=\frac14\left[1+\frac{q-p}{4}\frac{a}{d}\sin(2d\eta/3)\right].
$$

For p different from q this determines $\eta$ on $|\eta|\le0.5$.
Feed the resulting interval into
$P_9=|\langle r_9,VU^\dagger T\rangle|^2/2$ for the calibrated ray
$r_9$. Use the same inferred strength for the matched control.
The inference requires the port labels, common drive, clock and
transport assumptions. It takes no angle, loop meter, draw or
sign from 9 as input.

**Ordinary second draws.** In 1,280 pairs, orient the difference
in plus indicators, crossed minus matched, by the sign of $(q-p)z$
in the crossed arm. The preparations share random draws within a
pair. Different pairs have independent streams.

| Reading | Prediction | Mean ± one standard error |
|---|---:|---:|
| Oriented change at 3 | +0.04869 | +0.05313 ± 0.00627 |
| Oriented change at 9 | −0.02733 | −0.03516 ± 0.00515 |
| Independent crossed groups at 3 | +0.09738 | +0.11250 ± 0.02462 |
| Work at 2–3 from second offers | 0.08333 | 0.08495 ± 0.00807 |

There were 68 sign changes at 3 and 45 at 9. In the independent
comparison, 3 recorded 199 plus signs out of 640 for the positive
orientation and 127 out of 640 for the negative one. Errors use
the paired differences or the independent groups. Work uses the
calibrated meter variance. It is the source-first work on one
contact. On the [whole write](../recoil/MEMORY.md) other contacts
also contribute.

**Controlled thresholds.** The other 288 settlements bisect the
two detector probabilities with known draws. The inferred interval
from 3 predicted all 16 held-out brackets at 9. For example, for
p = 1, q = 5 and $z=\pi/2$, 3 gave [0.2986907, 0.2986947].
This predicts [0.2265182, 0.2265396] at 9. Its measured interval
was [0.2265281, 0.2265320]. Numbers round outwards. Omitting V
missed 16 of 16. With a 0.001 allowance per probability, the full
prediction still agrees in all cases and omission is excluded in
14. Two small turns at q = 5 remain unresolved by that check.
Precision from controlled draws is unavailable from a single sign.

## 2b · What the shared observations establish

A rule using only the matched local scalar inputs misses the
orientation response. The [bounds](BOUNDS.md) quantify the minimum
rotation under broader transport assumptions. These particular
marginals also admit independent hands. The [joint sign comparison](../EVIDENCE.md)
asks a different question. Neither a gravitational clock shift
nor a material loss paying for the [first write](../funding/README.md)
has been established here. Spindle remains the reference.

## Reproduce

From the repository root, the first command repeats the full runs
and compares the archives. The others use saved deliveries.

~~~sh
p=model.candidate_laws.unison_knot.neutral
python -B -m "$p.acquire" ../large-defect-collider
python -B -m "$p.read"
python -B -m "$p.bounds"
python -B -m pytest -q model/candidate_laws/unison_knot/neutral
~~~
