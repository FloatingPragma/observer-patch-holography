# Which way does the entropy response point?

**The same two pair measurements give opposite signs one count apart.**
On the reference the response is −.00853266 before the first visit and
+.00853266 before the second. The sum over a sweep is a boundary
difference. Its long-time mean vanishes even on nonstationary inputs.
This tests a possible directed source on the [echo preparation](echo_energy.md).

[Records](modular_current.json) · [Reconstruction](modular_current.py) ·
[Operator and entropy checks](test_modular_current.py)

## Compare the two pairs at one age

Use the [calibrated three-colour follow-up](patch_charge.md) on 0–16–12,
with the lower at 3, fixed exterior and all electric waits. The Level 1
wiring comes from release `20261203-electric-seams-v1`, seed 2026120113,
manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`.
The simulated trials use independent prepared copies. Stop just before
A on 16–12, or after A just before B on 0–16. Keep the same orientation
in both tests.

Let X and Y be the odd exchange projectors on those pairs respectively.
At the reference each pair has six even probabilities (1−p)/6 and three
odd probabilities p/3. Holder 16's one-visit repeat gives p=3−4r.
Put s=ln[(1−p)/(2p)]=.55007253. Up to constants the negative logarithms
of the two pair distributions in their sign bases are K_A=sX and K_B=sY.
Keep this calibration fixed. Measure

    J = i[X,Y],        current = s²⟨J⟩ = 2s² Im⟨YX⟩.

At the reference this is the derivative in nats of the B pair entropy
under the modular variation exp(−it K_A) at t=0. Indeed differentiating
the entropy gives the change of the mean of the fixed K_B. The same
statement holds on the rival with identical pair marginals. The tests
also difference the entropies after tracing out 12. This parameter t is
not a measured proper time.

Use a coherent choice of odd query at **one** stop. Unlike the
[staggered comparison](../consensus/metric_response.md), neither arm
undergoes a visit between the two query times. Keep the common yes flag,
erase the route information and count the ports with success operators
(Y−iX)/2 and (Y+iX)/2. Their probability difference is Im⟨YX⟩ per
original attempt. Retaining a route mark makes the two rates equal.

An independent instrument uses only holder 16. From the chosen stop
perform one A and two waits versus three consecutive A visits, then
compare 16's colour before and after B, averaged over four bases.
These exposures and the first instrument's phase reference are supplied.
Write Pⱼ for the Y mean after j A visits. Up to a common electric
phase A=exp(−iπX/2). Thus

    r_three − r_one = (P₁−P₃)/4 = Im⟨YX⟩.

The identity holds on any input. Copying the X answer before these
visits and leaving it unread removes the difference.

## Predict both readings from a different pulse

On a stationary sweep mixture, P₁=P₀ since the following B preserves Y.
Also P₀+P₂=P₁+P₃ by the quarter turn. The [earlier pulse](../row_27/patch_clock.md)
at holder 16 measures D₁=P₂−P₀ by **two visits versus zero**. The
receipt stores the repeat difference r₀−r₂ = D₁/4. It predicts
the first port difference −D₁/4 and the second +D₁/4.

| Launch | Ports before A | Difference before B | Fixed current before A |
|---|---|---:|---:|
| Reference | .10488810, .11898795 | +.01409985 | −.00853266 |
| Uniform on 26 | .15384615, .15384615 | 0 | 0 |
| Same pair tables as reference | .11197493, .11190111 | −.00007382 | +.00004467 |

Absolute error .0001 on each rate permits .0004 disagreement between
two independently measured differences. This resolves the reference
against a mark. With the one-visit repeat at that precision the slope
error is below .0024, since |ds/dp|<6 in the corresponding interval.
The reference current error is below .00021. Resolving the rival's small
sign needs finer readings, for example .00001 per rate. These are
required tolerances conditional on the preparations, phases and stops.

## Why no persistent directed term follows

For F=BA and the same fixed J, expansion of A=I−(1+i)X up to phase gives

    J + A† J A = A† Y A − Y = F† Y F − Y.

Starting before B, replace A by B and Y by −X on the right and use
the sweep AB. The [exact test](test_modular_current.py) clears powers
of two and checks both identities on all 27 colour words. Summing over
n sweeps leaves just the final minus initial projector reading. The
fixed current averaged over 2n counts therefore has magnitude at most
s²/(2n), with exact cancellation on every stationary launch. Counts
refer to the unperturbed sequence sampled on separate copies.

The reference and uniform launches differ by .1316583 radians per
continuing count on the [relative action comparison](echo_energy.md).
They agree on zero mean directed current. A single clock phase can
therefore be misleading. The comparison supplies neither a measured
radial pressure nor the [boosted proper region](directions.md) needed
to identify an Einstein component. Other stresses remain open.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
python -B -m "$p.modular_current"
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_modular_current"
~~~
