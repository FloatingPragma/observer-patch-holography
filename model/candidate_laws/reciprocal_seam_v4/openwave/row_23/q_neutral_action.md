# What would it cost to run the hand during the field write?

**2a · In two proposed interactions a change of the clock fringe
predicts an electric comparison.** In one control BK's mean stays fixed while its variance
rises by 9/64. A broader class of electric controls must change at least
one field second moment to respond to the incident signal. Conservation
can force independence of the hand from that signal without fixing its
rate.

[Four sharp inputs and control predictions](q_neutral_action.json) ·
[Replay](q_neutral_action.py) · [Tests](test_q_neutral_action.py)

## Which operations are available?

Use the [Q release](../row_26/q_release.md) on Level 202 r3000,
release `20261203-electric-seams-v1`, seed 2026120202, shot 0, manifest
SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
After BC then AB and CD, keep each sharp word AD, AC, BD, BC. Count free
field writes from closure. Add 1597170000 to each short address.
Supply the [neutral hand](../row_27/q_paired_hand.md) on 7765→7773,
upper 4 and vacancy 0. Their charges coincide. With faces frozen at
write one, the [registered contact](../../SPEC.md#the-local-comparison)
has zero internal flux and exchange action g(I−S), g = π/4. S swaps
the two orders. At write two the link reads 2/81 on unperturbed copies,
so do not launch an integer-tree analyzer there.

For the **proposed joint experiment** prepare the write-one field means on new
copies as displacements of the [c5 vacuum](../../../reciprocal_seam/SPEC.md#declared-construction),
with common covariance and fixed central flux. Supply the hand input
independently. This supplies a fluctuating field with the recorded
means. No sharp tree restart on that fluctuating field is assumed.
The [earlier split proposal](../joint_field/ACTION.md) adds the exchange
to the electric generator and then applies the magnetic generator.
Equal charge makes the joint write exactly F exp[−ig(I−S)], F the free
field write. This uses the electric square only once. The action on each
part is the usual Schrödinger kinetic term minus the expectation of its
generator. Any fixed angle in place of g preserves Gauss sums, the
[centred field price](../row_26/q_action.md) H* and the exchange price.
Locality and those conservation laws leave the angle free. The registered
separate operations do not specify a simultaneous exposure.

## A held test at BK

Consider alternative first generators on this same interval. In addition
to the electric square use

    g(I−S) + λ x (cI−S),        x = E(7765→7767),     c = 0 or 1.

The oriented electric dependence is a diagnostic choice. Each interaction
is local at 7765, commutes with the electric square and is bounded below
in combination with it. The sharp input *means* μ of x are 4/9, 4/9, 0, 0.
Prepare k = 0,1,2,3 coherent ordinary visits on the isolated hand before
joining it to the field. At exit measure only occupancy of 7773 on each
copy. For arrival probabilities pₖ,

    z = p₂−p₀ + i(p₁−p₃) = exp[2i(g+λμ)−2λ² Var(x)].

Indeed the conditional probability is sin²(g+λx+kg) and Gaussian
averaging gives the expression. The held check p₀+p₂=p₁+p₃=1 also
tests the stated ideal readout. The phase of z_AD conjugate(z_BD) fixes
λ by multiplying by 9/8 on |8λ/9| < π. The same result must hold with
AC and BC. A common nonzero complex gain cancels. An extra π in the
exchange angle is invisible, and without a branch bound the phase
difference alone allows λ to shift by 9π/4.

On separate copies, read E(7784→7787) at write two and subtract the
parked-hand trial. The signs S = ±1 have equal weight on each input.
For each sign the extra electric phase translates the integrated magnetic
flux by −κλ(c−S) times the incidence column of x. Both incident faces
have unit weight. BK shares just one, with the same incidence sign.
The next electric shifts are therefore −6λ(c−S) by the registered
free map. Each conditional variance is unchanged. After ignoring S,

    Δmean = −6cλ,      Δvariance = 36λ²,      W = 6(1+c²)λ².

W is the centred excess defined below. The same changes hold on every
word. At λ = 1/16 the signed fringe change in argument is 1/18 radian
for either c, while the predicted mean changes are 0 and −3/8. Both
variances increase by 9/64. Reversing λ reverses only the mean change
and phase contrast. For λ = 0 both electric changes vanish. At visibility
above .885 and absolute probability errors .0005, the inferred λ can miss
by at most (9/4) asin(2√2·.0005/.885) < .00360, away from a phase wrap.
The error on the mean forecast is below .022. Conversely a measured
variance change 9/64 ± .02 would force |λ| < .067 in this family,
checking the phase branch independently. Even λ = π with c = 1
would pass every integral-x frozen comparison, since I−S has
eigenvalues 0 and 2. The continuous-input variance change would be
36π². These are design limits on simulated alternatives, without a
measured clock exposure or joint-release data.

## Why a field-dependent turn must leave a trace

Allow any continuously differentiable two-order unitary V(E) before F, depending on
electric links incident to the two hand ends, with finite quadratic
moments. No extra stores, selectors or memory. Pool the two complementary
entrances k = 0,2, giving I/2 on the hand. Write K=h A⁻¹ᐟ² C, h=1/3,
κ=18, χ=1/108 and P=A⁻¹ᐟ²Φ−KE/2. Then

    H* = χ (‖P‖² + Eᵀ(I−KᵀK/4)E).

In the moving electric coordinates the c5 Gaussian has zero symmetrized
P,E cross covariance by completing this square. Let ∂_f denote the
direction of the oriented boundary of face f. Conjugating P_f through V
adds −iκ V†∂_f V /√A_f. Its sign follows from [E,Φᵀ]=iκ Cᵀ.
The symmetrized product of P_f minus its incident mean with any function
of E has zero mean in this displaced Gaussian. Hence, with the *same*
incident mean subtracted on both trials,

    W_f = χ Δ⟨(P_f−⟨P_f⟩in)²⟩
        = χ κ²/A_f · 𝔼 tr[(∂_f V)†∂_f V]/2 ≥ 0,     W = Σ W_f.

Here P is evaluated immediately after V. Equivalently at exit use the
quadrature y′+K(E′−Kᵀy′)/2, y′=A⁻¹ᐟ²Φ′, by inverting F. Measuring
this second moment needs a calibrated quadrature instrument. The
ordinary energy change adds 2χ⟨P⟩in·Δ⟨P⟩ to W. A measured change of
means alone need not give W, nor does W equal a controller bill.

Conservation of H* plus g(I−S) on **all inputs** forces W=0 on a
zero-P-mean Gaussian with the pooled hand. The hand's mean exchange
price stays fixed since its conditional input is I/2. Thus every
moving derivative vanishes by full Gaussian support. V is constant
within a central sector. Conservation on individual hand inputs now
requires V to commute with S, leaving a rotation and a scalar phase.
Dependence on static central data is unconstrained. A second clock
on 7413→7458 has the same factorization argument.

## A lower bound from the fringe alone

At the two hands' appointments the local electric means at 7765 and
7773 differ between AD and BD by d = 4/9 times one oriented face
boundary restricted to the incident links. Its weight is one.
The [mode coordinates](../row_26/q_lift.md) give electric covariance
Σ = 27 √D (I−D/4)⁻¹ᐟ² with D=KᵀK on the moving subspace. Since
0 ≤ D ≤ 4I/3, Σ ≥ 27D. For x, Dₓₓ=2/9, so 6 ≤ Var(x) ≤ 9√3 by
Cauchy–Schwarz. This gives visibility above .885 in the example.

Let v be that restricted boundary. The local covariance dominates
3 vvᵀ, so the squared Gaussian separation is at most d²/3. For a
fixed electric input z is a two-component projection of the unit Pauli
vector of V†ZV. Its directional speed is at most twice
√(tr[(∂_f V)†∂_f V]/2) by the Pauli commutator. Interpolate the two
local Gaussian means with fraction t. Their interpolated density is the
weighted geometric mean of endpoint densities times at most
exp[t(1−t)d²/6], on their common support. Bound the geometric mean
by the arithmetic one. Integrating the derivative and applying
Cauchy–Schwarz gives

    (W_f,AD + W_f,BD)/2 ≥ 3 exp(−d²/24) |z_AD−z_BD|²/(4d²)
                       > 3.76575 |z_AD−z_BD|²   for a nonzero contrast.

Use calibrated probabilities here. The example forces more than .00910
in these units. This tests a signal-dependent hand on a specified
Gaussian input. The two incident classes each occur in both entropy
groups of the [paired test](../row_26/q_paired_ratio.md). Their
distinction by itself supplies no opposite area slopes. A physical
duration, propagation speed, shared field energy and onset of a running
coupling remain separate comparisons.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_23.q_neutral_action`
from the repository root.
