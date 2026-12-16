# A hidden oscillator can preserve every complete field record

**2a · Alternative realization.** On the finite moving field space one
extra oscillator per plane suffices to reproduce the entire free write
and assign **4/3 times the centred cost** to every observed displacement.
This tests identifiability. It enlarges the [registered c4 representation](../../../reciprocal_seam/SPEC.md#declared-construction)
and supplies neither a new v4 operation nor evidence for hidden modes.

[Checks](test_q_lift.py) · [Two-part update](q_strokes.md) ·
[Mixed price](q_cross_cost.md) · [Actual AB responses](q_seven.md)

## All complete writes, including impulses

Use the same [quantized field and bracket](q_action.md). In a positive
singular plane of K, let s be its singular value, x=s²≤4/3,
r=√(1−x/4), θ=arccos(1−x/2). The canonical coordinates

    Q = √(2χr/s) E,            P = √(2χ/(sr)) (y−sE/2)

have [Q,P]=i. The step sends (Q,P) to (Q cos θ+P sin θ, P cos θ−Q sin θ).
The centred cost H* is sin θ times (Q²+P²)/2. On this plane alone,
λH* with λ=4/3 cannot generate the write. Indeed θ<λ sin θ<2π.
For the first inequality use the [integral for f](q_clock_cost.md),

    θ/sin θ = f(x) < 1+x/[6(1−x/4)] ≤ 1+x/4 ≤ 4/3.

Let a be the visible annihilation operator and b an independent oscillator,
initially in its vacuum, uncorrelated with all visible systems. Set

    p = (λ sin θ−θ)/(2π),
    l = √(1−p) a − √p b,       h = √p a + √(1−p) b,
    H = θ N_l + (θ+2π) N_h + θ/2,     N_j = j†j.

At one write the extra turn is the identity since N_h is integral.
The unitary factors as exp[−iθ(N_a+½)] ⊗ exp[−iθN_b]. The scalar θ/2
chooses the visible oscillator phase. Any different fixed reference
phase must be matched separately. Weyl ordering both enlarged modes
without compensating their constant shifts this phase by θ/2+π.

At each complete record b is back in its vacuum. Induction gives the
same probabilities for every sequence of visible endpoint operations,
including outcomes carried to later decisions and calibrated impulses.
Even interference with an idle arm agrees under this vacuum and phase
convention. A hidden mixture with zero means can preserve ordinary
visible probabilities while changing that interference.

For endpoint inputs with the hidden vacuum, H has visible coefficient
θ+2πp=λ sin θ. The mixed terms with b average to zero. Differences of
expectations thus give λ times the H* differences. This applies to
superposed displacements and their polarized quadratic comparisons.
The visible space is invariant under every integer step, so filtering
by **any polynomial** in 2I−T−T⁻¹ preserves the identification. In
particular it works simultaneously on the moving parts of the gain,
compensated and combined AB drives. Static Gauss prices and phases
between charge sectors need separate conventions. Nor does the example
realize λ=1, establish a ratio of elapsed times, or measure work on a
supplier. An [independent clock](../row_27/q_bk_clock.md) could test λ.

**Minimality within a restricted class.** Assume a positive stationary
number-preserving quadratic extension, the same visible endpoint map
and the required compression on *every* visible displacement. In a
step eigenspace of phase θ with m visible dimensions the generator has
frequencies θ+2πj for integers j≥0. Its compression lies strictly between
θ and θ+2π times identity. Projection from the visible subspace onto
the lowest lift and onto the sum of higher lifts must each be injective,
or one vector would violate one strict inequality. Thus at least 2m
dimensions are needed in this eigenspace. Two scalar price tests alone
do not impose this hypothesis.

## One additional timed comparison

Start with the same AD closure, held charges and opposite ±1/6 AB phases
as in the [nine-return test](q_seven.md). Supply a shutter **halfway**
through the first interval on fresh copies. A and B compare the AB
electric mean for the minus pulse less the plus mean divided by 1/3.
Call this K₁⁄₂. The [recorded lags](q_seven.json) give three moments
of weights w=54x times the squared AB electric projection,

    Σw=9,              Σwx=19/3,            Σwx²=130/27.

* For the [two constant shears](q_strokes.md) in electric-first order,
  the electric answer waits through fraction a then changes linearly.
  K₁⁄₂=9 max(½−a,0)/(1−a) ≤ 4.5.
* For the principal oscillators the answer is R=Σw/(2r).
  Convexity bounds R below by the value at the mean and above by
  the secant through 0 and 4/3. Thus 4.95711 < R < 5.03377.
* For the specified extra turn, the two rotations at halfway are
  opposite. The answer is L=Σw(1−2p)/(2r). The maximum of 2p is
  (√7/3−arccos(3/4))/π < .052. Using 1/r ≥ 1+x/8 gives L>4.64125.
  Also R−L=Σw√x(λ−f(x))/(2π) ≥ (49/54)/(2π√(4/3)) > .12506,
  using √x ≥ x/√(4/3) and λ−f(x) ≥ 1/3−x/4.
  Hence L<4.90871.

With exact earlier responses and timing, error below .004 per signed
mean separates these three alternatives. This comparison is conditional
on an independent intermediate appointment and stable pulse calibration.
A +4π lift with half the admixture preserves the cost and gives the
principal answer at halfway. More generally +2πm with admixture p/m
agrees with the principal evolution on the entire 1/m grid. Any finite
rational grid has such a common denominator.

Run `python -m pytest -q --pyargs model.candidate_laws.reciprocal_seam_v4.openwave.row_26.test_q_lift` from RER.
