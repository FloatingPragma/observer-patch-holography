# How much exchange takes place along a route?

**Observer 291 can recover all four contact strengths from its own returns at counts 1, 3, 5 and 7.** The experiment uses a binary question before each exchange. It works even when the five colours are correlated. A control changes two strengths while preserving both the first far arrival and its amplitude. The local returns resolve the change.

[Calculation](contact_ruler.py) · [Raw hit probabilities](contact_ruler.json) · [Checks](test_contact_ruler.py) · [Undisturbed transmission](packet_clock.md)

## 2a · One end reads the path

Use the [Level 4 bridges](../row_26/shared_relays.md) 291–290–481–483–480 on release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are simulated follow-ups. Number the four contacts from 291. A visits 1 and 3, B visits 2 and 4. Keep all live, repeating AB. All five stocks have the same charge. The internal field and held exterior contribute only common phases.

On matched copies 291 replaces its colour with one named ray or an independent uniform blank. Before each active contact its left holder asks whether its colour matches that ray. Keep both outcomes, preserve coherence within each answer and apply no feedback. The read is a supplied intervention. At one elapsed count on each fresh trial 291 asks again. Form the tag minus blank match probability times 3/2. Count continuing records since launch including waits. In separate reverse trials 480 launches just after the first unmarked A, immediately before B. Match the ray in the shared chart. The calculation supplies the alignment and assumes that questions fit between visits without changing their strengths.

For a contact with exchange angle θ write p = sin²θ. The colour factor of the [native visit](../../SPEC.md#the-local-comparison) is cos θ I + i sin θ S up to overall phase. Pull a match test on either end back through the visit. Its diagonal terms are the old match projectors on the two ends with weights 1−p and p. The cross term connects different answers at the measured end, so summing over the two recorded outcomes removes it. This operator identity holds even with spectators or earlier marks. Thus each pair of local contrasts evolves by

    (x,y) ↦ ((1−p)x + py, px + (1−p)y).

The contrast begins at one at the sender and zero elsewhere. No assumption about the original colour distribution enters this recursion. Each p must stay fixed across its visits.

### Recover the unknown strengths

Suppose the first j−1 strengths are known. Compute the return at 2j−1 with link j closed. Its excess over the measured return is exactly

    pⱼ (p₁ ⋯ pⱼ₋₁)².

The earliest possible influence must go straight to the near end of j, remain there at visit j and come straight back. Opening j reduces the weight of that stay by pⱼ. A component crossing j cannot return in time. This proves the formula on any finite alternating chain starting at the first link. A closed earlier link hides everything beyond it. Even stops at the sender repeat the previous odd stop. In this single-end protocol no earlier stop can determine pⱼ.

| Measured contrast | Reference | 1% change | Uniform | Lag-two rival |
|---|---:|---:|---:|---:|
| Sender at 1, 3 | .5, .375 | .5, .375 | .5, .375 | .5, .375 |
| Sender at 5, 7 | .3125, .2734375 | .3125, .2734375 | .3125, .2734375 | .3125, .2734375 |
| Far end at 4, withheld | .0625 | .0625 | .0625 | .0625 |
| Far end at 4 without intermediate marks | .00734292 | .00781036 | .05408654 | .00734292 |

Both directions agree. The inferred p values are all 1/2. Their product predicts the far result, preceded by three zeros. Divide the stored arm values by 10¹⁰ to recover probabilities. The two rows are blank and tag, in that order. The [first three preparations](../row_26/overlap_reference.md) and the [rival](../row_26/lag_reserve.md) are supplied. Under replacement the last and first agree to the displayed precision even without intermediate marks. A [phase pulse](signed_cost.md) retains information the replacement destroys.

## 2b · Could these strengths measure a proper radius?

Test the extra hypothesis that the radial distance from 291 to 481 is proportional to the sum of their two intervening exchange angles, with the same proportionality across preparations and no change induced by probing. This would hold, for example, if angles accumulated at one fixed rate throughout flight at a common proper speed on a straight radial path with no waiting. Require the short branch 0 ≤ θ ≤ π/2. Define a contact duration in units of the registered exposure by t = 4 asin(√p)/π.

For returns x,y at counts one and three, p₁ = 1−x and p₂ = 1−(y−x²)/(1−x)². Allow 10⁻⁶ absolute error per raw match rate including calculation error, hence .000003 per contrast. Independent interval substitution gives |t₁−1| < .000004 and |t₂−1| < .000039. The ratio of the two-link sums between preparations lies in **(.999957,1.000043)**. Reading counts one and three at 480 gives the same resolution on the other two links. The bounds assume ideal marks and the fixed gate family.

The [zero-offset uniform-curvature comparison](../row_26/volume_control.md) predicts a proper radius ratio **1.00050205** at 1% mixture. Thus the proposed ruler and that spatial interpretation cannot both hold with those errors.

* **Sensitivity.** On the reference change the second duration to 1.001004105 and the third to .998997476, chosen to keep p₂p₃ = 1/4. This gives precisely the proposed first radial change to displayed precision. The far count-four contrast stays .0625. The third return at 291 drops to .374802845. The change exceeds .00019, against .000006 combined error.
* **Branch.** Changing only the second duration from one to three preserves all marked contrasts. Without marks the count-two contrast at 481 from 291 changes from .208954 to .291046. Adding four units to a single exposure leaves even its unmarked exchange identical up to common phase. These altered gates are sensitivity controls outside the registered rule.

The records measure material exchange. The marks disturb the continuing source, the unmarked transmissions change with its correlations, and an extra wait during which no exchange occurs can leave all these strengths fixed. No measurement here establishes the short angles as optical travel times, spatial lengths or clock lapses. Neither the enclosed mass change nor a cosmological horizon follows from this instrument.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$p.contact_ruler"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_contact_ruler"
~~~
