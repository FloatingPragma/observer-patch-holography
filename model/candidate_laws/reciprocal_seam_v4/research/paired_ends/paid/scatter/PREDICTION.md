# What must the third collision show?

**1 · The first two launches bound reflection and the
outgoing pitch windows under the declared contact.**
The held charged histogram and the switch then predict
the withheld neutral loss. This second check needs only
the energy balance and the fitted dispersion.

[Calibration and inference](RECOIL.md) ·
[Forecast](forecast.py) · [Decision](score.py) ·
[Terminal comparisons](terminal.py)

## How are the intervals propagated?

Use the fitted box in z and A at P = 192. Enclose
the kinetic term A K over the box. For each y = tₚ²
the denominator √z + √(z+(1−z)y) is concave. Include
both endpoints and the stationary point 1/(y−1)
when y > 1 and the point is inside. Widen by
δ = 2.4 × 10⁻⁸ for the change of the rest term.

The port factor √[(1+√(z/(z+(1−z)y)))/2] increases
with z. Require the price lower bound to exceed .15
for this forecast. The derivative in the rest price
has magnitude at most 1/(2√2 Eₚ) < 3. Allow 3δ plus
10⁻¹² for the end profile before division by √2048.
The [finite checks](test_collision.py) compare the
actual port and the unperturbed factor at every
allowed pitch, depth, speed and rest coupling.
These are numerical checks on the specified family.

Let the kinetic midpoint plus neutral frequency be h,
the port midpoint u and the respective component
radii d and r. Put s = ‖u‖ and ρ = ‖r‖. With τ = 3072,
the generator uncertainty times duration is bounded by

    D = τ [max d + gρ(2s+ρ) + δg(s+ρ)²].

The scalar rest shift drops out. Write U for the
nominal flight under diag(h)+g uuᵀ. A single integral
of the difference of the two unitary evolutions bounds
the output vector error by D. Keep the bins satisfying
|hₚ−h₀| ≤ .025. Add D to the norm outside these bins
before squaring. The windows are chosen without access
to the held pitch counts.

## Can the prediction distinguish two contact strengths?

Let R retain q < 0 and let G be the real symmetric
gradient of ‖RUψ‖² in the generator. In its eigenbasis
the derivative of U multiplies each perturbation entry
between eigenvalues a,b by

    −iτ exp[−iτ(a+b)/2] sinc[τ(a−b)/2],    sinc t = sin(t)/t.

This follows by integrating the single insertion and
extends to equal eigenvalues. Apply the derivative to
ψ, contract against RUψ, take twice the real part and
symmetrize. The first order probability allowance is

    Σₚ |Gₚₚ| dₚ + 2g Σₚ |(Gu)ₚ| rₚ + δg |uᵀGu|.

The nonlinear part of the contact costs at most
2τ[gρ²+δgρ(2s+ρ)] in this derivative. Two insertions
in the integral bound the vector remainder by D²/2.
Twice this remainder plus the squared vector change
cost at most 2D² in probability. Allow an extra 10⁻⁸
for numerical evaluation on reflection and on the
outside norm. The [matrix tests](test_collision.py)
compare the derivative against an independent matrix
exponential routine including repeated eigenvalues.
The numerical allowances are separate from the
ideal count bounds.

For L at depth eight the windows are −22 to 24 and
258 to 284. The predicted outside probability is below
.00481 and the charged count gives .00002080. The
ordinary and reduced contact predictions for reflection
are disjoint. The reduced data fail the ordinary
forecast. The protocol fixes the pitch holdout. The
quantitative reflection bound and terminal comparisons
are additional tests on this simulated family.

## Does the held energy balance?

Apply the fitted kinetic intervals to the charged
histograms with the folded cumulative allowance.
Subtract the net switch bill. At depth eight L predicts
a loss from .0738382 to .0738479. The neutral clock
gives .0738424 to .0738435. Replacing the final
clock with the initial one fails this test.

On a separate copy stopped at 1448T counts with seed
4077605827 the switch supplies about −.00122577.
Omitting the switch gives a prediction near .037236
against .038461 from the mark. Including it restores
agreement. The early stop fails both late pitch tests.

## Which charge participates?

At the held launch use fresh copies with seed 4077605826.
Write bₚ for the unconditional probability at p with
q < 0 and B = Σ bₚ. The following comparisons include
all attempts. The charge effects are applied on the
reflected sector. A trial outside that sector gives
the reference response.

* Use the calibrated electric coefficient κ and an
  oriented test cut with reference f = ±1. The yes
  rate is [1+B sin(κ((f+Q)²−f²))]/2. With |Q| ≤ 3 the
  phase is on the short branch. Divide the contrast by
  B, invert each sine, then divide the phase difference
  by 4κ. Propagate both endpoints on each quotient.
  At depth eight the L interval is contained in
  [−3.00016,−2.99985] and R in [2.99985,3.00016] thirds.
  This separate test cut is absent during propagation.
* Compare the two orders of the
  [spatial half turns](../packet/ARRIVAL.md) about X
  and Y. The orbital maps agree. The spin lifts differ
  by a minus sign on either odd delivery. The joint
  probability of reflection and a minus report is B,
  zero with a trivial order and B/2 on erasure.
* Mix two independent reflected charges of the same
  sign equally between two arms. Tracing the marks
  leaves a momentum mixture since each p has a distinct
  mark q. Equal momenta on the two arms contribute an
  extra half times the squared spin overlap to the
  probability of one charge on each output. Unequal
  momenta give one half. Thus the unconditional rate is

      [B² + |⟨s₁|s₂⟩|² Σ bₚ²]/2.

  The common spin label is X positive in the projected
  port basis. The product of the X and Y turns takes it
  to X negative at the same axial pitch. The [occupied
  minors](test_collision.py) check both particle and
  vacancy signs. The law supplies graded exchange.

For each bin the simultaneous allowance ε gives a bound
2Bε + mε² on the error in the sum of squares for m
selected bins, using measured B. Combine this with
the error on B² and the final binary reading. At depth
eight L reads .2125724 for matched arms and .1832183
with one arm turned. The independent product prediction
B²/2 fails for matched arms. A controlled phase can
imitate an exchange sign. This experiment distinguishes
the stated alternatives on the supplied apparatus.
