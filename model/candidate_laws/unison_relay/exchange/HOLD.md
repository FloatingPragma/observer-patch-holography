# Can a released hand record time spent waiting?

**1 · 2a.** Yes, at the level of the registered free rotation. After
60 stationary writes the first detector signs strongly favor keeping
the rotation over skipping it. They also distinguish two specified
changes applied everywhere. **2b.** The signs leave both local clock
rates at 13 and 5 too uncertain to calibrate their relative proper
durations or the [depth of 5](../echo/GEOMETRY.md).

[Held preparation](../echo/FLUX_PLAN.md) · [32 sealed histories](../echo/flux.npz)
· [Receipts](../echo/flux_receipts.json) · [Reader](hold.py) · [Scores and read locations](hold.json)

## What is being timed?

Use the existing L0 Relay trials on the selected start 2025012. Each
run kept the same initial appointment, used a fresh detector draw at 5
on write 3 and continued with fresh inputs after write 4. The controlled
offers prevent every transfer on writes 5 through 64. Every contact
still occurs. Each home advances the supplied modular reference by
$\pi/(6\log 3)$ per active write. After release, follow the hand that
waited at each home through every transfer, including even ones.
Score the first active sign it reaches, then stop following that hand.
Of 640 hands, 363 reach a sign and 277 remain unread through consent.
Each unread hand contributes a likelihood factor of one. These are
32 continuations of one preparation.

All twenty receivers can recover this comparison after delivery.
The [reader](hold.py) uses the contact words, partner order and opening
contrasts. It reconstructs the initial pulse and the links needed for
transport from those data. It never reads simulated links, seeds or
detector draws. The hand identity is a prediction of the declared
exchange rule. Each row of the output list gives trial, hold home,
active write and detector home. A hand may move after release before
the detector reads it.

## Fixed comparisons

These are retrospective comparisons specified after counting the
opportunities and before testing the competing rates. Let $s$ multiply
the registered free rotation on the 60 held writes only. Use $s=1$
everywhere else. Preserve the actual contacts, pulses, transfer rule,
detector and reset. For each first detection divide the reference
probability of its recorded sign by the rival probability and add the
natural logarithms. A value above $\log 100=4.60517\ldots$ favors the
reference at the chosen threshold for that comparison.

| Affected hold homes | First reads | Skip turns | 12% slower | 12% faster |
|---|---:|---:|---:|---:|
| All | 363 | 55.817 | 19.412 | 45.430 |
| 13 alone | 17 | — | −0.938 | −0.384 |
| 5 alone | 18 | — | 1.092 | 4.496 |

The last two rows reuse the corresponding hands of the first. None
of their four comparisons crosses the threshold. The sign at each
active detector can change later appointments. At the instant before
the draw, its mask, arriving hand and predicted probabilities are
already determined by the recorded prefix and the proposed response.
This is a sequential sign likelihood. Later appointments are used only
for later predictions. Conditioning on the entire future route as if
it were independent of the sign would be invalid. The pulse and
detector calibrations are supplied. These scores compare readings
on the observed histories, with no new settlements or simultaneous
error guarantee.

## How much rate ambiguity remains?

In a separate exploratory search over $0.7\le s\le1.3$, the common
rate survives the numerical exclusion test in two outer intervals,
$[0.8888,0.9022]$ and $[0.9896,1.0054]$. For example $s=0.895$
gives a log ratio of 0.953. The site-13 test retains the full range.
The site-5 test retains [seven intervals](hold.json). With separate
rates the two log scores add, since a held hand has just one hold
site. Both $(s_{13},s_5)=(0.7,1.3)$ and $(1.3,0.7)$ survive with log
ratios 2.669 and 1.602. Even the extrema of the trial ratio
$[7/13,13/7]$ remain possible under this test.

The [spacetime paper](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
uses two *exact* compensated fringes to identify time. Here the signed
readings are finite, noisy and taken after intervening pulses. There
is a structural limit outside any bounded search. Put
$\rho=(3+\sqrt5)/2$. Replacing $s$ by $s+12m$ for an integer $m$
leaves every triplet rotation unchanged. It multiplies the doublet
by $\exp(-2\pi i\,60m\rho)$ over the hold. All pulses preserve the
blocks. Since $60\rho$ is irrational there are arbitrarily large $m$
with this phase arbitrarily close to one, by rational approximation.
All finitely many sign probabilities then approach their original
values together. No finite likelihood threshold bounds the common
rate above without an extra restriction on turns.

A multiplier on this instrument can represent a frequency change,
a duration change or both. Reading it as proper time needs a stable
frequency in proper units and a link to the same clock during the
earlier return. The held hands alone supply neither. In particular,
the two intervals for a common rate cannot replace a local rate
comparison in the [affine clock argument](../echo/Clock.lean).

## Numerical check

On the triplet the free turn is $Q+z(I-Q)$ for the axial projector
$Q$ and $z=\exp(-i\pi s/6)$. Multiply these factors in their actual
order with every measured pulse. The resulting amplitude is a
polynomial of degree at most 60 in $z$ plus a doublet coefficient
times $\exp(-i\,60\rho\pi s/6)$. After the hold, the fixed transport
and final detector act linearly on the coefficients. Squaring the
modulus gives the plus probability. The reference agrees with the
[direct reader](../trace.py) to $4\times10^{-15}$ on these readings.
[Tests](test_hold.py) also check off-reference probabilities by dense
turns, reciprocal gain words and a separate link implementation.

For the [Spindle derivative bound](../../unison_spindle/clock_drift/README.md),
remove the scalar midpoint of each generator. With $D=60\rho\pi/6$,
the first two vector derivatives have norms at most $D/2,D^2/4$ by
unitarity and the product rule. Writing a sign probability as half
of one plus the expectation of the outcome reflection gives
$|p''|\le D^2/2$. On each of 3,000 rate cells of half-width $h$, set
$c_i=p_i(0)+D^2h^2/4+10^{-8}$ for the recorded outcome of read $i$,
with zero denoting the cell centre. Taylor's inequality and a logarithm
tangent give an upper bound on the log likelihood throughout that cell,

$$
 \sum_i\log c_i+h\left|\sum_i p_i'(0)/c_i\right|.
$$

Subtract this from the reference log likelihood with each probability
reduced by $10^{-8}$. Retain cells whose lower bound is at most
$\log 100$. The derivative inequality is analytic. The floating-point
calculation uses a numerical margin without formal interval arithmetic.

Run from the repository root with the existing Python environment.

~~~sh
python -B -m model.candidate_laws.unison_relay.exchange.hold
python -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/unison_relay/exchange/test_hold.py
~~~
