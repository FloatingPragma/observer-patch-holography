# Three complete echoes on one comoving clock

**Two increasing delays always fit some positive constant expansion rate.
A third exact return distinguishes that fit from every bounded interval
clock**, even on the late expanding side. Neither optical labels nor
another observer's clock rate enter the decision. Finite bins can settle
some comparisons and leave others open.

[Predictions](echo_interval.json) · [Calculation](echo_interval.py) ·
[Exact bin checks](test_echo_interval.py)

## 2b · One sender, one mirror

For example, repeat the [Level 3 return](../row_27/centre_beacons.md)
from observer 346 at face 127 to face 115 at 325. The simulated follow-up
on release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256
`3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`
has a four-count central return. Its two launches 64 counts apart
were direct beacons. The repeated echo triples below are **conditional
predictions**.

On one continuing clock identify three increasing send readings τᵢ and
their own complete echo delays qᵢ. Retain misses separately. Require one
affine clock calibration over the experiment, fixed comoving positions,
a fixed optical round-trip increment and prompt reflection. Remove known
instrument delays. The two proposed relations between optical time t
and local time τ are

    expanding half-line       b−t = C exp(−Hτ),  C,H>0
    bounded interval          x/(1−x) = C exp(hτ),  x=(t−a)/(b−a),  C,h>0.

These are supplied clock laws. Identifying a fixed interval action of
the [guide current](guide_current.md) with physical ticks is a separate
premise. The static stations in the [diamond test](../row_27/conformal_echo.md)
have a different prescription for the mirror and the clock.

## An exact decision

For each trial H>0 form

    Fᵢ(H) = exp(−Hτᵢ) [1−exp(−Hqᵢ)].

The expanding law fits exactly when all three agree. A common clock
shift scales them equally and a change of unit rescales H inversely.
For q₂>q₁, F₂/F₁ decreases from q₂/q₁ to zero. Its log derivative
is −(τ₂−τ₁) + q₂/(exp(Hq₂)−1) − q₁/(exp(Hq₁)−1), strictly negative.
Thus two echoes determine a unique fit H₁₂. Nonincreasing delays
already exclude this expanding law.

On the bounded interval write δ for the fixed optical increment divided
by b−a. Each launch has 0<x<x+δ<1. Then

    exp(hq) = 1 + δ/[x(1−x−δ)].

Three equal exact delays are themselves impossible. More generally set
α=H/h. Up to one positive factor common to all sends,

    F(H) = ((1−x)/x)^α − ((1−x−δ)/(x+δ))^α
         = α ∫ from x to x+δ of u^(−1−α) (1−u)^(α−1) du.

For α≥1 the integrand decreases strictly, so two F values cannot agree.
For 0<α<1 its logarithm has strictly positive second derivative
(1+α)/u² + (1−α)/(1−u)². The integrand and hence its integral over a
translated interval of fixed width are strictly convex in x. Equality
of the first two values forces the third **above** the second. Therefore
on increasing delays the bounded law requires **H₁₂ < H₂₃ < h**.
If h itself is calibrated, two complete echoes suffice to test H=h.

## Finite resolution and a control

Choose sends 64 local units apart, h=ln(4)/64, initial odds 3/2 and
δ=1/54. All sends lie beyond the midpoint. Delays 3.59172, 7.39635,
29.58308 yield bins **4, 8, 30** for reception in (n−1,n] after a
boundary launch. Exact rational powers verify the bins. Even allowing
each send gap in [62,66] with these delay bounds intact, at
r=exp(−H)=63/64 one has

    F₂/F₁ ≤ r^62 (1−r^8)/(1−r^3) < .967,
    F₃/F₂ ≥ r^66 (1−r^29)/(1−r^8) > 1.095.

The two fitted rates lie on opposite sides of this trial rate. No
constant H fits. By contrast **4, 8, 15** admit both laws. Use
H=h=ln(2)/64 with a round trip of 1/27 of the initial half-line distance
to b, or initial bounded odds 100 with δ=1/2700. More generally sending
the initial odds to infinity at fixed product of odds and δ recovers
the half-line delays wherever the returns finish before the tip.
There is no uniform precision separating the laws. Changing optical
distance or allowing uncalibrated per-trip waits also defeats the test.
This comparison alone assigns no source-dependent rate or gravity.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_28
.venv/bin/python -B -W error -m "$m.echo_interval"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_echo_interval"
~~~
