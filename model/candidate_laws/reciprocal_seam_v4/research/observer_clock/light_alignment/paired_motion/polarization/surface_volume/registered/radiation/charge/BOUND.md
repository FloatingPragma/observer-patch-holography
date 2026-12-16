# Can coupling to both polarizations supply the missing rest energy?

**No for the lowest charged sector of the following
uniform construction.** The field and exchange give
a ground threshold below .176 per matched write.
The low-momentum massive relation with the same wave
speed would require more than .424. This argument
allows arbitrary photon correlations in the true
lowest sector and does not assume a sharp pole.

[Mode calculation](modes.py) · [Energy checks](test_energy.py) ·
[Charge recoil](MOTION.md) · [Geometry](FIELD.md) ·
[Transfer to the irregular chart](DEFECTS.md)

## Which joint law is excluded?

Use the uniform infinite product of the horizontal
honeycomb and a vertical line. Keep the two-step
field and choose its positive principal oscillator
generator. Assign zero energy to the blank vacuum.
The charged sector is one v4 lower with its
[longitudinal electric field](ISOLATE.md), relative
to the distant store. Use its electrostatic cost U
and no other site energy. Use the same oscillators
in the affine electric spaces at every charge
position. They describe the divergence-free field.

For a move along e translate the local electric link
by three in thirds. The longitudinal projection changes
the equilibrium field to that of the next site. Translate
the oscillating part by the remaining projection, with
no momentum change and no added phase. Choose the real
Weyl translations in the convention of the [held
delivery](../HELD.md). For reverse moves use the
adjoint. This fixes the vacuum matrix element, including
its phase. Sₑ exchanges the endpoints with that
translation, acting as identity elsewhere. It is a
self-adjoint involution.

The generator on charge positions times the oscillator
Fock space is

    H = U + dΓ(ω) + g Σₑ (I−Sₑ),       g = π/4.

Here dΓ(ω) counts each excited mode at its principal
frequency. The exchange term is positive and bounded
by 10g because it is five times g on the diagonal
with unitary neighbours of weight g and degree five.
It gives a self-adjoint sum on the free field domain.
The estimates below verify that each translation
has finite one-particle norm. This is a simultaneous
generator, distinct from an alternating sequence of
contact exponentials. Its free field agrees at integer
writes with the [specified shears](FIELD.md). Locality
of a complete interacting write is not assumed.

## Oscillator price of a translation

On one mode let E be the electric coordinate and y
its unit drift, using the [field matrix](FIELD.md)
with entries a,b,c,d and strengths u,v. The extended
face brackets use h = 1/3 and κ = 18 as on the
[parent action](../../../../../../../../../openwave/joint_field/ACTION.md).
For each turn matrix W set [Eᵢ,Φⱼ] = iκ Wⱼᵢ.
Weight the face momenta in the drift by h times
the inverse area, with inverse area six on the side
loops. Thus [E,y] = i(u+v)/(2χ). Only the observable
momentum combination y acts on the electric mode.

At 0 < ω = acos((a+d)/2) < π its principal quadratic is

    χ ω [−c E² + (a−d)(Ey+yE)/2 + b y²] / [(u+v) sin ω].

Indeed b > 0 and the determinant of the bracketed
form is sin² ω by ad−bc = 1. Its Hamilton matrix
is ω times (M−I cos ω)/sin ω for M the update
matrix. The expression in parentheses after division
by sin ω squares to −I. Exponentiation gives M.
Subtract the vacuum constant. The [matrix tests](test_field.py)
also exponentiate the generator independently.

For a projected electric increment of amplitude
three the added occupation is

    n(u,v) = (−c) / [12 (u+v) sin ω].

This is the translated vacuum energy divided by ω.
For a real edge multiply by its squared projection
on the mode and integrate. Let Nₑ be that total
occupation. The coherent vacuum overlap is
exp(−Nₑ/2), obtained by expanding in number states.
U accounts for the equilibrium field. It has no
oscillator occupation.

## A bound independent of momentum quadrature

Use horizontal eigenvalues λ₋, λ₊, triangular symbol
f = λ₋λ₊ and depth symbol δ as in [the field calculation](FIELD.md).
Integrals below use normalized angular measure on
the three independent phases. Write G = 12U. The
[certified integral](ISOLATE.md) gives G < 1/3 and

    ∫ [1/(λ₋+δ) + 1/(λ₊+δ)] = 2G.

Take the trace per cell of two owners. The five
oriented links of a cell give one horizontal wave
polarization, two mixed bands and two longitudinal
directions. Exceptional zero wave numbers have zero
measure. Each mode's squared link projections sum
to one. Using cell translations and the inversion
exchanging the two owners, the sum of Nₑ on the
five incident links of one owner equals the integral
of n over the three wave bands. Equivalently, each
edge is counted twice when summing over both owners.

* On the horizontal wave, u = f/9 and v = 2δ/3.
  Put X = 2−a−d. Then −c ≤ X ≤ u+v,
  1−X/4 ≥ 5/18, and u+v ≥ (λ₋+δ)/3. Since
  sin ω = √[X(1−X/4)], Cauchy gives
  12 ∫ n ≤ √[(18/5) × 3 × 2G].
* On the mixed bands u = 0 and v = 2(λ±+δ)/3.
  Here 12 n = 1/√[v(1−v/16)] and 1−v/16 ≥ 7/12.
  Summing both bands and applying Cauchy on their
  combined measure gives 12 ∫ Σ n ≤ 2√[(12/7) × (3/2) G].

The sum of incident occupations is below .377433.
Take the state with zero total momentum, constant
charge amplitude on the two sublattices and oscillator
vacuum in the translated frame. Its expectation
bounds the lowest rest energy E(0) by

    E(0) ≤ U + g Σ_incident [1−exp(−Nₑ/2)]
         ≤ U + (g/2) Σ_incident Nₑ < .176.

For precision about the momentum sector, translate
the oscillators by minus the charge's cell address
and Fourier transform the address. This is a unitary
change of coordinates on the direct sum of the
position sectors. In each fibre a hop includes the
corresponding oscillator translation of coordinates,
the link displacement and the cell phase. The vacuum
is invariant under translations of coordinates.
Thus the trial above is a normalized vector in the
zero-momentum fibre. The bounded hopping operator
depends continuously in norm on the cell phases.
The construction requires no normalizable constant
position vector on the whole lattice.

The [ball upper bound](modes.py) is .175925 rounded
up. Midpoint sums on 16³, 32³ and 64³ grids give
vacuum trial estimates .10220, .10227 and .10229.
These estimates play no part in the exclusion.

## Why photon recoil cannot rescue the lowest branch

Compare vertical phase k with zero, holding horizontal
cell momentum fixed at zero. In the translated frame
the only k-dependent part is

    −g [exp(ik)T + exp(−ik)T†],

where T is unitary, including the photon translation.
Evaluate both signs on the **same** unit vector of
energy within ε of the infimum at zero. The two
terms odd in k cancel. Boundedness of T gives

    E(k)+E(−k)−2E(0) ≤ 4g(1−cos k) + 2ε.

Let ε tend to zero. This uses the variational
principle on the complete coupled system. If
E(k)² = E(0)² + c²k² + o(k²) with E(0) > 0, the
left side divided by k² tends to c²/E(0). The
right side tends to 2g. The [vertical wave reading](FIELD.md)
in the blank sector fixes c² = 2/3 in layer units.
Consequently E(0) ≥ c²/(2g) = 4/(3π) > .424.
The two bounds are incompatible.

This excludes a common massive dispersion for
the lowest branch with the given zero of work,
exchange rate and free wave clock. The equilibrium
exchange is a separate control where the curvature
bound is saturated. The estimate does not identify
the charged infimum with a pole or exclude other
species, additional material work, a different
clock link or a different kinetic rule. In particular
the nonzero charge record by itself carries no spin
or exchange-statistics measurement.
