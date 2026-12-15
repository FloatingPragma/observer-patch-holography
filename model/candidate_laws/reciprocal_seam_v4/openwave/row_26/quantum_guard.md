# How much can a coherent boundary reading recover?

**Even allowing coherent measurements, one reading with the reference variance of the six-owner guard can supply at most 60.65% of the required area slope on this comparison.** The bound covers any fixed one-copy instrument on the three central electric strips. The ordinary number record discards some of that information. The bound leaves other physical area measurements open.

[Calculations](quantum_guard.json) · [Reader](quantum_guard.py) · [Oscillator and integral checks](test_quantum_guard.py) · [Number detector](field_entropy.md) · [Pulse and one-sided test](steady_packet.md)

## 2a · What C and D can compare

Use the supplied free Maxwell comparison and the six equally likely signed electric directions of the [constant plateau](steady_packet.md). Vary **t=A²** from zero on every trial, leaving the sign and axis unreported. This differs from varying the probability of a fixed pulse. C uses a clock strip |T|<ℓ inside the plateau. D requires the matching records for C's tests in that frame. Supply the calibrated currents, continuum vacuum, common reference and coherent control of the chosen modes. These are predictions for the limiting description. No finite sphere delivery is assumed.

Let Y be the recorded boundary value in nats on one copy, for example η times an independently surveyed proper area at fixed volume. Use the same calibration and detector at every t, retaining failures. An independent ancillary system in a fixed preparation is allowed. Write σ for the reference standard deviation of Y. For any bounded such output on these strips,

    |d⟨Y⟩/dt| at 0+ ≤ σ ℓ⁴ √(35π⁴/768).

For the conformal ball slope (4π²/15)ℓ⁴, even the one-sided test needs **σ ≥ 1.249152… nats** to cancel the slope. For comparison, the inherited [six-owner completion record](../../../reciprocal_seam/openwave/row_26/rim_capacity/receipt.json) has weights 2,30,100 out of 132 on log counts 0,ln 5,2 ln 5. Its variance is (430/132−(230/132)²) ln² 5 ≈ .573836. Any instrument with that variance has a shortfall above 1.0358 ℓ⁴ at the full target. With errors, require the lower bound on the required slope to exceed the upper bound on σ times the displayed coefficient plus any extra allowed response. The variance of this separate register is an example. There is no identification of that guard or its unit with the physical area of C's ball.

## Why number measurements alone do not suffice

Use modes with [the strip normalization](field_entropy.md). In each electric component the reference is thermal with occupation n(x)=1/(exp(2πx)−1). For the selected axis the coherent displacement is ±√t ℓ² h(x), where

    h²(x) = (2π²/3) x(1+x²)/sinh²(πx).

For any finite family of orthonormal mode filters vᵢ, diagonalize the compressed occupation matrix by a unitary change of filters. Put Nᵢ=⟨vᵢ,n vᵢ⟩ and mᵢ=|⟨vᵢ,h⟩|². Choose phases so the displacements are real. For instance use h normalized in each of the 192 intervals of the number experiment, so mᵢ is the integral of h² on that interval. Take finite subbands away from zero first. All three components may use the same family by enlarging the collection.

On one axis write bᵢ for the lowering operators. At the reference the three components are independent. The variation is a sum over axes with weight 1/3. In each component,

    δ⟨bᵢ† bⱼ⟩ = δ⟨bᵢ bⱼ⟩ = ℓ⁴ √(mᵢmⱼ)/3 = Mᵢⱼ.

A relative sign flip on one mode preserves the entire joint number distribution. Comparing (|00⟩+|11⟩)/√2 with (|00⟩−|11⟩)/√2 on two modes can distinguish the normal and flipped settings. This gives a control that tests information lost by the number record.

## Exact bound on any finite set of oscillators

The symmetric logarithmic derivative L solves 2ρ′=ρL+Lρ at the reference. Its squared norm I=tr(ρL²) is the quantum Fisher information. The usual [information inequality](https://arxiv.org/abs/quant-ph/9808009) has a short proof here. For the first moment operator Z of any fixed detector, Cauchy–Schwarz applied to Re tr[ρ L(Z−⟨Z⟩)] gives a squared derivative at most I Var(Z). The recorded variance dominates Var(Z), since a measurement with effects Eᵧ obeys Σ y²Eᵧ ≥ Z². Expand Σ(yI−Z)Eᵧ(yI−Z) to see this, or integrate over outcomes.

For one component put K=ℓ² Σ√mᵢ(bᵢ†−bᵢ). Averaging the two opposite displacements and including the axis weight gives the right derivative [K,[K,ρ]]/6. This puts L in the span of the centred real quadratics below. In fact each term shifts thermal occupation labels by a fixed difference and the ratio of the two reference probabilities depends only on this difference. Moving ρ through the two factors and dividing each matrix entry by the sum of its two probabilities therefore keeps a quadratic. The scalar term centres L. All moments used here exist for the finite product of thermal modes.

Set Dᵢⱼ=Nᵢ+Nⱼ+2NᵢNⱼ. Thermal independence makes the following rows and different unordered pairs orthogonal in the symmetrized covariance. Their derivatives fix the coefficient of each quadratic in L by dividing by its variance.

| Comparison | Right derivative | Variance |
|---|---:|---:|
| bᵢ† bᵢ−Nᵢ | Mᵢᵢ | Nᵢ(1+Nᵢ) |
| bᵢ† bⱼ+bⱼ† bᵢ, i<j | 2Mᵢⱼ | Dᵢⱼ |
| bᵢ²+(bᵢ†)² | 2Mᵢᵢ | 2(1+Dᵢᵢ) |
| bᵢ bⱼ+bⱼ† bᵢ†, i<j | 2Mᵢⱼ | 1+Dᵢⱼ |

Summing squared derivatives divided by variances over three axes gives, with ordered pairs,

    I/ℓ⁸ = (2/3) Σᵢⱼ mᵢmⱼ [1/Dᵢⱼ + 1/(1+Dᵢⱼ)].

The 192 modes per component give 3.54834742 + .86354189 = 4.41188932. The capped number detector alone gives .11024890. If the target is instead its smaller entropy slope 2.62294732 ℓ⁴, the required σ using these same oscillators is at least 1.248755 nats. The [test](test_quantum_guard.py) checks the quadratic result directly in the number basis, using a finite displacement and an independent inversion of the symmetrized product on truncated ladders.

## Removing the frequency and bin cutoffs

Replace Dᵢⱼ by the multiplication kernel D(x,y)=n(x)+n(y)+2n(x)n(y). For c=0 or 1 the functions

    √(D+c) (vᵢ⊗vⱼ) / √(Dᵢⱼ+c)

are orthonormal because both the ordinary and the n-weighted inner products are diagonal. Bessel's inequality against (h⊗h)/√(D+c) bounds the corresponding sum by the double integral of h²(x)h²(y)/(D+c) on the positive quadrant. This includes overlapping complex filters. Taking finer h-weighted bins on compact positive subbands approaches the integral by continuity. Increasing the subbands gives its full value. This argument does not require h itself to have finite unweighted norm at zero.

Let f(x)=x(1+x²)/sinh(πx), extended evenly. Since 2D sinh(πx)sinh(πy)=cosh(π(x−y)), and D+1 gives cosh(π(x+y)), the combined bound is

    I/ℓ⁸ ≤ (8π⁴/27) ∫∫ f(x)f(y) sech(π(x−y)) dx dy

on the whole real plane. For the Fourier transform with kernel exp(ikx), sech(πx) transforms to sech(k/2), and x/sinh(πx) to sech²(k/2)/2. Both follow by Fourier inversion from the beta integral for sech powers, using u=exp(2x) in the forward integral. Applying 1−∂ₖ² gives the transform of f as (3/4)sech⁴(k/2). The double integral is therefore

    (9/16) ∫ sech⁹(k/2) dk/(2π) = 315/2048,

by the same beta integral. The bound is **35π⁴/768**. The frequency check integrates the two positive frequencies directly. The exclusion uses the analytic value and interval arithmetic on the guard variance.

### Which infinite measurements are covered?

Take the von Neumann algebra generated by these finite strip modes in the supplied vacuum representation. For bounded self-adjoint Z the [Kaplansky density theorem](https://msp.org/pjm/1951/1-2/pjm-v1-n2-p06-p.pdf#page=2) gives bounded strong approximation by self-adjoint operators from the finite-mode algebras. The directed union is an algebra since any two finite sets lie in a common finite span. Approximation also preserves second moments. For the compact pulses the global Fock displacement vectors are norm analytic in real amplitude A near zero. Sign averaging cancels odd powers. The derivative in A² at zero is therefore a finite sum of vector functionals, continuous on these approximants. The same bound passes to the limit without assigning a density matrix to the infinite strip. Extra independent vacuum modes can be absorbed into the measurement.

A survey using independently varying material records, additional correlated modes, many copies as one input, changing its calibration with the preparation, or reading an unbounded quantity without a controlled truncation needs its own analysis. The [angular reduction](angular_strip.md) extends the bound to the indicated open Maxwell diamond on this preparation. Further surface labels require separate tests. A violation would exclude this detector model on the specified domain. It would not establish a failure of gravity or fix the proper area unit.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$m.quantum_guard"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_quantum_guard"
~~~
