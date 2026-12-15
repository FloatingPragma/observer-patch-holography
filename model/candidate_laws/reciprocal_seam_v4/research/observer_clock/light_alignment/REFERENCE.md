# Can moving arrivals predict the work at zero current?

**Yes, on this guide with a dispersive reference.** Both receiving
pairs recover the same stationary deposit from two moving
preparations without specifying the price origin. The comparison
also works with a different exchange strength. Its success cannot
select that strength or identify the lower as an electron.

[Design](REFERENCE_PLAN.md) · [Charged deposits](TRANSFER.md) ·
[Reference](reference.py) · [Round trips](ranging.py) ·
[Finite samples](store_counts.py) · [Tests](test_reference.py) ·
[Scalar proof](Stationary.lean)

## A distance comparison on the same contacts

Use the [same ten holders and exterior per preparation](GUIDE.md),
Level 4, `20261203-electric-seams-v1`, seed 2026120113,
manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
The [two-emission comparison](../../../openwave/row_27/middle_guide.md)
separates the first return from later pulse shape on a different
guide. Here one lower suffices. Supply a sharp release facing the
relay. Each of 1236, 1239, 1238 and 1244 can ask any other in
this set. Count local writes from release.

On fresh trials at each of the first three stops the relay
checks for the lower. At the first frequency above .00025
make that same check on another bank and read the sender
one through six writes later. Count the joint event over all
attempts. For d successive links the relay's first response
is at d. The next visit at the relay faces away. The earliest
return requires staying there once and crossing d links back.
Its joint probability is p^(2d) times the stay probability,
where p is a one-link transfer. The stay factor is 1−p on
the ordinary guide and s−p with the sum port below.

The first round trip takes 2d+1 writes. Every earlier return
has zero probability. The weakest first return exceeds .00059
in all 120 comparisons, including both directions, both
instruments, the additional exterior and the changed law.
An absolute rate error below .00024 preserves these decisions.
After removing the turnaround wait the two incoming cuts
1236/1239 and 1238/1244 have corresponding ends two links
apart. This defines one pair spacing. The front travels half
a spacing per write. This is a one-dimensional calibration
on four holders. It supplies no three-dimensional volume.

## A reference built on the occupied guide

Measure the [charged transfer and odd probabilities](../../../openwave/row_23/guide_price.md)
on sharp copies. Over a visit with its common phase suppressed,

    A = cos(w) I + i a X + i b Z,
    a = g sin(w)/w,    b = d sin(w)/w,    p = a².

Here d is half the electric price difference, distinct from
the link count above. Supply a balanced flag. In one arm do
the visit. In the other, exchange both placements and their
electric writes immediately before and after the visit. Apply
this rule to the entire matching, leaving waits alone. On the
sum flag the occupied block is (A+XAX)/2 = cos(w) I + i a X.
On the other flag it is i b Z. Thus success has probability
s = 1−b² and the conditional transfer is p/s. Measure both
on fresh sharp launches. The [calculation](reference.py)
records both controlled exchange costs, averaged over both
outcomes. The cost of the flag apparatus is unspecified.

Prepare the travelling reference ray from that measured
conditional transfer. For either central receiving pair,
read the probability of the left arrival together with a
success after A and separately with two successes after B.
Divide the first rate by s and the second by s². The difference
times 5/2 gives u, the signed reference current. Only active
contacts enter those histories. The whole guide succeeds
twice with probability s(1+4s)/5 because the two outer
holders wait on B. Normalizing the central rates by that
global probability would change the prediction. Marking the
arm destroys the interference. Every failure is retained.

## Why this combination of records?

Use k for the phase increment per pair beyond π, v for the
ordinary signed current, E for the [half difference of deposits](TRANSFER.md)
and x = 1−cos k. The two products have half splittings ω and θ
per sweep. With P = diag(1,−exp(−ik)) the ordinary interior
product is P† A P A. Replacing A by the normalized sum block
gives the other product. Taking traces gives

    y = 1−cos ω = 2(1−s)+p x,    z = 1−cos θ = p x/s,
    2−y = s(2−z).

Both products apply on the two interior receivers through
one sweep. No boundary condition on an infinite guide enters.
On the branch with multiplier exp(−iω), differentiation in k
gives the change of right occupation across B. Indeed the
derivatives of P and P† insert the right projector on the
two sides of B with opposite signs. Divide by two for writes.
Thus v = p sin(k)/(2 sin ω), and u has p/s and θ instead.

To obtain the work law stretch both visits by a factor λ,
holding the coupling and electrical setting fixed. Differentiating
the eigenphase with respect to λ gives the sum of the two live
expectations after removing the common price. They are equal.
The two traceless generators have unit axes n and m after
division by w. The product axis lies along a linear combination
of n+m and n×m, orthogonal to n−m. The state before B is on
the corresponding branch of the reversed product with the
cross term reversed. Its projection on m equals the original
projection on n. Hence the mean is the occupied A expectation
that the terminal qubit measures above the price midpoint.

Both terms in y scale as sin²(λw). Differentiating at 1 gives
E = w cot(w) tan(ω/2). In particular E differs from ω/2.
With K = (w cot w)² and E₀ the zero-pitch contrast,

    E²(2−y) = K y,    E₀² s = K(1−s),    v² y = s u² z.

[Eliminating y and z](Stationary.lean) gives

    E₀² = E² (1−v²/(s u²)).

Use nonzero u and resolved positive factors. The weight s follows
from the two cosines. It does not turn the reference into a
universal light signal. In fact

    s u² = (p/4) (1−x/2) / (1−p x/(2s)).

On the short branch p < s, so this squared speed decreases
strictly with x. The measured first return speed stays fixed.
A single change of length or clock units cannot remove this
dependence. The neutral long-wave speed and the unweighted
sum-port current both miss the stationary reading in every
tested moving comparison.

## Recover the price origin independently

Write γ = 1/√(1−v²/(s u²)). On the positive branch alone
T = C+γ E₀. Read T at .04 and .125 and divide the difference
by the change in γ. Infer C and predict C+E₀. This calculation
receives no stationary deposit or negative-branch price. C is
an offset relative to the low receiving port. The common
one-lower price still cancels from every transfer.

| Exterior | Exchange | Measured E₀ | Predicted positive deposit at zero current | Measured deposit |
| ---: | ---: | ---: | ---: | ---: |
| −1 | g | .009820489 | .79534138 to .79534151 | .79534145 |
| 0 | g | .029450941 | .81595352 to .81595362 | .81595357 |
| −2 | g | .009820489 | .79534138 to .79534151 | .79534145 |
| 1 | g | .049049744 | .83751200 to .83751210 | .83751205 |
| −1 | 3g/4 | .011547916 | .60076021 to .60076030 | .60076026 |

Both receivers agree. The two-branch check uses .04, −.04,
.073, .125, .36 and .8 separately. Its largest discrepancy
from the stationary contrast is below 10⁻¹². These pitches
were reserved after inspecting the first series. The f = 1
exterior was added for this comparison. The other stationary
values were already known. The exchange control uses the same
alphabet, routing, fields and symmetries.

**Resolution.** The table propagates a calibration allowance
of 10⁻⁹ per raw probability and for the store spacing, with
fixed preparations, gate phases and ladder overlaps. The
[interval evaluation](reference.py) includes the amplification
from both paid switches. Its numerical allowance of 10⁻¹³
precedes the nonlinear divisions. It rejects unresolved
currents or a nonpositive lower bound for the square root.

The [sampling calculation](store_counts.py) uses seed 2026121504
and 2³⁰ simulated independent attempts per frequency via binomial
draws. On f = −1 and 0, each receiver uses two moving settings
with 19 frequencies each and eight stationary frequencies.
For 184 frequencies the union of Hoeffding bounds gives
simultaneous error at most .001 at radius .00007726.
The calibration of the spacing is allowed the same tolerance.
The positive-only fits give E₀ within .00672 to .01381 on
f = −1 and .01780 to .04227 on f = 0 across both receivers.
All four predictions overlap the independent stop readings.
The sampling budget assumes registered clocks and ideal
preparations. It cannot resolve every small difference between
the reference choices.

This establishes a work comparison on prepared charged waves.
The apparatus keeps one lower throughout, and the contrast
varies with the exterior. Assigning a free rest energy requires
a separately priced change of charge content and identification
of the excitation by additional measurements.

```sh
m=model.candidate_laws.reciprocal_seam_v4.research.observer_clock.light_alignment
python -B -m "$m.ranging"
python -B -m "$m.reference"
python -B -m "$m.store_counts"
python -B -W error -m pytest -q -p no:cacheprovider --pyargs "$m.test_transfer" "$m.test_reference"
```
