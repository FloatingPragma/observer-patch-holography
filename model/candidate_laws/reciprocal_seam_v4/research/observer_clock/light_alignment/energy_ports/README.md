# Can a distributed detector weigh the mobile charge?

**Two receivers recover a control energy near .173 from
binary transfers. They also predict a second transfer
rate on withheld copies. With the full field, retaining
excited occupations lowers the upper bound on the minimum
purchase price to .21299.** The corresponding free
particle interpretation fails the recoil comparison even
when the detector coherently combines work across the
whole network.

[Instrument choices](PLAN.md) · [Pulse prediction](PULSE.md) ·
[Field contribution](FIELD.md) · [Recoil bound](RECOIL.md) ·
[Reader](reader.py) · [Replay](experiment.py) ·
[Checks](test_ports.py) · [Scalar identities](EnergyPorts.lean)

## Which experiment?

Use the [paid mobile preparation](../return_field/README.md)
on Level 4 of `20261203-electric-seams-v1`, seed 2026120113,
manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
The archive supplies the reciprocal chart. All prices,
transfers and samples here are calculations on a separate
extension. Observers 12 and 18 receive the results on
independent copies, each with the +3 partner at its own
address. The charge in flight has −3 in thirds. All 5111
active holders can report a placement and share the 6787
contact readings. Use all three return references, both
transfer rates and no seven-site increment.

Each observer counts continuing records after its local
release, including waits. The comparison supplies their
matching. Use angular work in radians per matched count
above the controller base of 2. Start from the blank
source with the [reversible work switch](../interchange/WORK.md).
A purchase refusal ends that trial. Record the entire
attempt log. The price meter can use a purchased column
without selecting an individual energy line.

## Make the detector from work amplitudes

For a placement i let Wᵢ be its held price above base,
N the occupation price and Uⱼᵢ the transported link
operation from i to j. Include the field write, spin
turn and memory signs of the [charged generator](../joined/FIELD.md).
Supply an orthogonal record space for each term. Set

    (Jψ)ᵢ = √(Wᵢ+N) ψᵢ,
    (Jψ)ᵢⱼ = √g (ψⱼ−Uⱼᵢψᵢ).

Both contributions to a link record have the charge at j
in the transported frame. The record carries that charge,
including its partner reference and field. There is no
second copy at the source. Squared norms sum to the
price form, so J†J = H. The apparatus assigns JJ† on
records and H on the input. This choice and the coupling
are supplied. A local implementation of the collective
apparatus on the registered v4 engine is unproved.

The first version maps to records by V = J H⁻¹ᐟ². The
second uses an externally driven pulse with generator

    D = [ 0   J† ]
        [ J   0  ].

The natural closed operator J has the domain of the
square root of the held energy, since the transfer rows
are bounded. Polar decomposition identifies each
nonzero spectral component of D with the two by two
exchange of amplitude √E between the charge and V's
image. The orthogonal complement in the records is
inactive. The pulse commutes with the assigned energy
D². Work in the interaction picture with ordinary
evolution compensated. One continuing count applies
exp(−iD). The gain can be checked on a held placement
in its field minimum with links disabled using the
[separate static comparison](../return_field/BOUNDS.md).
An isolated odd transported contact with the held
coupling disabled has squared strength 2g. The rate
and count matching remain apparatus inputs.

Enable the pulse for t counts. A line of price E reaches
the record space with probability sin²(t√E). For that
line the fraction of clicks on links is the hopping
price divided by E. Compare the hopping price on fresh
copies by [five signed matchings](../joined/RECORDS.md).
The [control](control.py) checks this prediction in both
banks. A link tag at two counts has unconditional
probability .11137646 on the control line. Keeping
only the link rows gives a two-count rate
at most four times the mean hopping price, since sin² x
≤ x². This control uses its own pulse, with the original
incoming preparation. Apply the operation in the
positive switch with the original incoming prices.
Projection onto affordable outputs can only lower this
transfer probability. This drive need not commute with
the original energy.

The source pays the purchase price and the controller
base. After purchase top up a separate store to total
credit eight above base for the phase comparison. An
energy-changing phase transfers the difference to or
from that store. Follow the [flag protocol](RECOIL.md)
at the upper limit. The pulse alone costs no net work in
the assigned energy. The drive, clock matching, supply
of the register and resets have external costs.

## What can be inferred from two counts?

At π/4 the full band is [.18694,.218]. At π/8 use
[.15497,.185]. Indeed the half-rate generator equals
half the sum of the full generator and W+N, whose
lower bound is .123. The original source has positive
success on both [bands](../impulse/README.md).
For the paid input's spectral law let p be the mean
of P(E) = sin²(2√E). The four-count rate is exactly

    4p(1−p) − 4 Var(P(E)).

| Rate | Two-count interval | Link rows alone at most | Maximum four-count shortfall |
| --- | ---: | ---: | ---: |
| π/4 | .57900 to .64625 | .380 | .00453 |
| π/8 | .50192 to .57456 | .248 | .00528 |

The shortfall is bounded by the squared width of the
P interval using the midpoint as a constant estimator.
A rejected four-count prediction can therefore expose a
wrong coupling or a band error. The two-count reader
inverts P on its first increasing lobe. The derivative
is 4 sin(4√E)/(4√E), decreasing and greater than two on
these bands. Integrating cos(4t√E) from t = 0 to 1
gives the sine ratio. Differentiating the integral and
using |sin x| ≤ |x| gives |P″| ≤ 32/3. Concavity,
Taylor's inequality and the same variance estimate
give, for a band of width d,

    0 ≤ mean(E) − P⁻¹(p) ≤ 2d²/3.

The reader expands the upper endpoint by this amount.
[Rate bounds](limits.py) use rational arithmetic and a
degree-31 cosine expansion with the degree-32 remainder.
The detectors omit the base consistently. A price added
to the charge but absent from J would change the work
register without changing the ideal taps. The taps alone
cannot settle that ambiguity.

## Independent count test on a control line

Cancel the transverse writes, keeping the static
observer reference and the full hopping rate. Use the
[numerical lowest column](../impulse/receiver.py).
The simulation exponentiates the complete pulse on the
decoupled vacuum sector. Its two-count probability is
.54620580 and its four-count probability is .99146010.
Each receiver uses 262144 independent synthetic Bernoulli
trials per stop. Only the two-count record and the
single-line, first-lobe assumption enter the prediction.

| Observer | Hits at 2 | Inferred energy | Forecast rate at 4 | Hits at 4 |
| --- | ---: | ---: | ---: | ---: |
| 12 | 143206 | .17146 to .17445 | .99005 to .99271 | 259933 |
| 18 | 143456 | .17186 to .17485 | .98967 to .99238 | 259995 |

Use two-sided Hoeffding intervals at risk .0025 each
for the four frequencies. Both forecasts agree and
both inferred intervals contain the directly calculated
work .17291874. This tests the inversion on synthetic
data. The field-enabled rates above are bounds, with
no archive of such transfer counts.

## Can this price explain motion?

On the control line take each of the [two position
maps](../impulse/README.md) divided by its longest
active step. This normalization checks the instrument,
without proving an optical ruler. Phase the work records
by ±1/8 along each axis and reverse. With a three-count
pulse read a transfer flag before applying the phase.
Include initial misses in the recovery probability.

| Positions | Operation | Midpoint recovery | Equal endpoint recovery | Midpoint gain on recovery |
| --- | --- | ---: | ---: | ---: |
| Pulse corners | V | .995689 | .995655 | .00082017 |
| Electric | V | .995901 | .995869 | .00078589 |
| Pulse corners | Three counts | .805834 | .805806 | .00080503 |
| Electric | Three counts | .806061 | .806035 | .00078283 |

For V on a stationary column the output before cutting
off unaffordable prices is H⁻¹ᐟ² J† phase J ψ /√E.
A sparse positive solve gives its norm squared. The
norm squared before the final inverse square root gives
its work. All control prices lie below eight. The pulse
calculation propagates both ways explicitly. The two
references to the parked charge agree at the precision
shown. The endpoint comparison passes the fixed 10⁻⁶
numerical distinction. Resolving this tiny difference
in a finite experiment would require a separate sample.

The [full-field test](RECOIL.md) avoids both of those
map choices. Under its clock and locality premises a
free price inferred from a positive three-axis pulse
gain would exceed .304 at π/4. The paid price is at
most .218. An energy-weighted detector alone cannot
identify this excitation as a free electron. A command
that changes internal motion or positions distributed
beyond the reporting contacts requires its own test.

## Can an unknown impulse explain the control?

The [motion comparison](MOTION_PLAN.md) drops the
assumption about the size of the delivered impulse.
After the midpoint pulse recovers the charge, let it
move for zero, one or two matched counts. On each
copy stop only once and record the address. Compare
the mean position at successive stops. Take the
work gain δ and the final energy standard deviation
on separate copies of the same preparation.

For a sharp free line of incoming price E, the speed
at the measured outgoing work would be
√(1−E²/(E+δ)²). Compare this with the magnitude of the
first mean displacement. A weaker prediction for an
unconfined freely translating packet with fixed momentum
populations is that its mean velocity stays constant.
Use the first displacement vector to predict the second.

| Map | First displacement | Sharp speed required | Second vector miss |
| --- | ---: | ---: | ---: |
| Corners | .01202 to .01770 | .07941 to .11403 | .000027 to .000250 |
| Electric | .01067 to .01651 | .07680 to .11103 | .000033 to .000173 |

These are calculated ranges over the six signed commands
and both parks. Each recovers more than .8 of attempts.
The zero command moves the mean by less than 10⁻¹⁰.
The second vector misses are small relative to motion.
No sample is claimed to resolve them. Dividing the sharp
speed by the first displacement gives factors from 6.43
to 6.61 on the corner reader and 6.72 to 7.20 on the
electric reader. No common length rescaling fits all
six commands exactly even within one map.

In fact the outgoing price spread exceeds six times
the gain in every test. Using that mean work as if it
belonged to a single outgoing line is unsupported.
The mean movement and its forecast concern the mobile
charge address on the cancellation control. Resolving
a freely translating component within the spread is a
different measurement.

## Replay

From the repository root in the model environment

```sh
export OPENBLAS_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.research.observer_clock.light_alignment.energy_ports
python -B -m "$m.experiment"
python -B -W error -m pytest -q -p no:cacheprovider --pyargs "$m"
```

The [tests](test_ports.py) include a dense live oscillator,
dephasing, a price change at fixed settings and the
charge trial in a separate number basis. Field modes,
trial prices and pulse propagation use floating point.
The analytic estimates include the indicated direction,
occupation and price errors. They do not enclose all
floating-point roundoff.
