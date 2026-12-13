# Can charge readings recover the bounded sweep price?

**Yes, given the two calibrated contact generators and stationary references.**
The [bounded action](../consensus/three_way.md#a-bounded-action-from-the-source)
already fixes a generator K on each triple. We recover its **mean above
its lowest line** from lower positions. Across twelve settings the error
is below .00530 radians per two continuing counts of A under the specified
tolerances. The inferred price and the conserved response to changing
duration are different.

[72 stationary calibrations](charge_lift.json) · [Calculation](charge_lift.py) · [Checks](test_charge_lift.py)

## Which triples and copies?

Use the [same 164,592 eligible issuers](eligible.md) at the two prescribed
gate settings. Release 20261203-electric-seams-v1, Level 202 radius 13,952,
seed 2026120202, manifest SHA-256
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`
supplies the sharp arrangements and contact priorities. These are simulated
follow-ups. Fix the exterior and electric reference, park the faces, keep
the writes and count waits. Use the same six arrangements of lower, upper
and vacancy. Isolation, terminal repeats and six stationary calibration
rays per setting with known upper-vacancy parity are supplied.

For example A,H,B = 1442341204,1442341236,1442341207 on panel 00. Its
six inferred prices, ascending within even then odd parity, are
(.1463, 1.0288, 2.4664) and (1.0085, 2.4461, 3.3286) radians per sweep.
The sharp mean excess is **1.591132 ± .002209**. The calibration uses
no measured phase against a bypass.

## Why the two angles add

For each ray v use the [terminal repeat](switch_action.md#work-and-phase-from-the-same-action)
on each contact separately. Each leaf's lower probability stays fixed over
the undisturbed sweep. Its change after one extra identical rotation,
together with the initial profile, determines the incident overlap
aⱼ with that visit Vⱼ. Known parity sets the idle contribution. On every
one of the 144 repeats a mark of the intermediate lower position changes
A's terminal frequency by more than .00015.

Write u = V₁v and V₂u = λv. Thus a₁ = ⟨v,u⟩, a₂ = λ⟨u,v⟩ and
a₁a₂ = λ |a₁|². Each generator hⱼ lies in [0,L] with
L = 18/108 + π/2 < 1.75 from the largest electric price and odd exchange
cost. An overlap is a convex combination of points on that short arc,
so it cannot vanish and −arg aⱼ lies in [0,L]. Consequently

    q = −arg a₁ − arg a₂ ∈ [0,3.5],       exp(−iq) = λ.

This gives the unique price in this interval, even when q exceeds π.
The [source interpolation](../consensus/three_way.md#a-bounded-action-from-the-source)
selects this very lift. Nominally all 72 prices are positive, between
.089 and 3.329. The smallest separation within a panel exceeds .020.

**Nearest turn control.** For mⱼ the incident mean of hⱼ, Taylor's
remainder about mⱼ bounds |aⱼ − exp(−i mⱼ)| by Var(hⱼ)/2 ≤ L²/8.
Hence |q − m₁ − m₂| ≤ 2 asin(L²/8) < .786, well below π. The means
therefore select the same nearest turn on every stationary ray. The
[independent duration detector](charge_energy.md) gives a tighter check.
Twice its stationary per-count reading differs from q by less than
.141 on all lines, and by more than .12 on at least one per panel,
including both allowances.

## Unknown inputs and errors

Reuse the [five charge frequencies](charge_energy.md#why-five-frequencies-suffice)
on fresh unknown copies after the blind wait. The receiver preserves
alternatives within a miss. For the same five rows and normalization R,
choose a by Rᵀa = q−q₀, with q₀ the lowest even price. Read a·y with
y the normalization and five rates. The sharp, correlated and two low
parity controls agree with direct source predictions within 3 × 10⁻⁸
numerically. The unused lag-five test checks the inferred populations.
It cannot independently check a phase convention.

* Allow 10⁻⁶ per repeat and initial position frequency at exact source
  calibration. As in the [switch test](switch_action.md), each overlap
  costs at most 92 × 10⁻⁶ in complex modulus error. All overlap moduli
  exceed .75. Thus each q costs at most
  2 asin(92 × 10⁻⁶/.75) < .000246 radians. The reference line stays
  lowest. For normalized true populations the excess costs at most twice
  this error.
* Separately allow 10⁻⁵ per charge rate and response entry. Including the
  residual coherences, each frequency residual is at most
  b = 2 × 10⁻⁵ + 2(.17¹⁰ + 10⁻¹⁰). Multiply by the absolute sum of the
  five fitted frequency coefficients, below 240, and add 10⁻⁹ for
  numerical error. The tests verify the linear residual on the stored
  inputs with rational arithmetic. These are sensitivity requirements.

The prices require the specified generators. A scalar offset to each
visit shifts both inferred angles and cancels in the excess. An unknown
price acting only on odd parity would change the even-odd gap while
leaving charge histories invariant. Integer returns alone also admit
whole turns. This conditional calibration supplies neither a natural
catalogue rest mass nor a conversion to physical time.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference
.venv/bin/python -B -W error -m "$p.charge_lift"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_charge_lift" "$p.test_charge_energy" "$p.test_switch_action"
~~~
