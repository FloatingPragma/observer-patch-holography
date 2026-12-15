# Four finite preparations for the area premise

**A fixed boundary reading can be tested without scanning arbitrarily weak pulses.** Compare two number preparations and two relative phases of a specified source mode. This predicts the full first variation of that reading on the untagged pulse. Access to those global control preparations and a common instrument is an additional requirement. No physical area has been measured here.

[Pulse](steady_packet.md) · [Surface sectors](sector_area.md) · [Thresholds](pulse_contrast.json) · [Calculation](pulse_contrast.py) · [Checks](test_pulse_contrast.py) · [Finite bound](SectorTest.lean)

## 2a · What to ask

For one axis of the compact pulse let |j⟩ denote j quanta in the normalized global pulse mode with the other inputs in their reference. Choose its phase by the real classical displacement. Write ν for the mean number at unit amplitude. C and D compare the same fixed bounded observable Z on each launch, including failures. A candidate is the independently calibrated edge contribution on the [surface code](sector_area.md). It must refer to the same proper-volume comparison throughout, or carry a separately measured volume correction. The tested readout can be local even though preparing the controls requires access to the source mode.

Record the mean for each of

    |0⟩,     |1⟩,     |+⟩=(|0⟩+|2⟩)/√2,     |−⟩=(|0⟩−|2⟩)/√2.

Call these means Y₀, Y₁, Y₊, Y₋. The vacuum is shared by all axes. Use all three axes with equal weight before averaging the results, unless their equality has been independently established. For t=A² the two coherent launches along this axis have amplitudes

    |ψ±⟩ = exp(−νt/2) Σⱼ (±√(νt))ʲ |j⟩ / √(j!).

The sign average cancels the odd terms. The first-order operator has a vacuum depletion, a one-quantum contribution and a vacuum to two-quantum coherence. Consequently

    d⟨Z⟩/dt at 0+ = ν mean_axes [Y₁−Y₀ + (Y₊−Y₋)/√2].

No frequency fit or gravitational coupling is used. Ignoring the last contrast fails on the [independent joint detector](test_pulse_contrast.py). If each mean has absolute error e, the derivative error is at most ν(2+√2)e before gain and preparation errors. An apparatus that changes with t has an additional derivative. A survey built from several ratios uses each normalized first variation separately as in [the covariance test](area_covariance.md).

**The target is conditional.** For the calibrated fixed-volume interpretation of Z, with the same matter entropy as the [untagged pulse](strip_limit.md), the negative of the bracket must reach 4π²R⁴/(15ν) for the one-sided ceiling, within the propagated errors. At R=1 this is .05724858 nats. At R=3/2 it is .28982096 nats. Those numbers predict a required contrast. They are not measured contrasts. The conditions remain to be discharged on v4.

## Independent source normalization

Use the dimensionless initial profile g of the [compact pulse](steady_packet.md) at A=1. With F=3g+rg′ and the nonunitary spatial Fourier convention exp(−ik·x), the pulse has electric transform F̂(k)(I−nnᵀ)e/2 by Fourier transformation of the curl. Divide the energy in each mode by |k|. The angular integral of the squared transverse projection is 8π/3, hence

    ν = ∫₀^∞ k |F̂(k)|² dk / (24π²)
      = (1/3) ∫₀⁴∫₀⁴ rs F(r) F(s) log[(r+s)/|r−s|] dr ds
      ≈ 45.97309311.

The second identity uses the radial sine transform with an exponential regulator removed at the end. The singularity on the diagonal is integrable. The [calculation](pulse_contrast.py) sets s=ur on one triangle. The test checks against the closed form (2660376064 ln 2 − 1336984542 ln 3 − 374238120)/21021. It follows by integrating the piecewise polynomial on each rectangle with the homogeneous degree-zero log kernel. For a monomial rⁱsʲ times the kernel, the divergence after multiplication by (r,s) is i+j+2 times the integrand. The resulting edge terms are elementary power-log integrals. The extra diagonal boundaries vanish in the limit because their normal flux is of order distance times log distance.

## When successful recovery excludes an area change

A shared sector label can be read on B while A performs a recovery check. Let Δ be the range of Z. Use a joint instrument or prove the Z marginal is preserved by that check. For two orthogonal inputs u,v let B(u,v)=Σₓ√(pₓ(u)pₓ(v)) be the classical overlap of all outcomes of the recovery test. Positivity of each joint effect bounds its u,v matrix element by the geometric mean of the two probabilities. Centre Z by subtracting its midrange and sum, applying Cauchy–Schwarz over its outcomes at fixed x. This gives 2|⟨u|Z|v⟩|≤Δ B(u,v), with the readout pulled back through the fixed encoding and noise.

Use X to distinguish (|0⟩±|1⟩)/√2, and a separate count test to distinguish |0⟩ from |2⟩. Their recorded overlaps Bₓ,B₂ bound the two contrasts above. The magnitude of the derivative is at most

    ν Δ mean_axes (Bₓ+B₂/√2).

Different joint detectors may be used if they preserve the same Z marginal. An approximation error in either arm's Z mean must be added to the corresponding contrast bound. At R=1 and an illustrative range 2 ln 5, a common upper bound on both overlaps below .010418 would already exclude exact balance by this fixed observable with the stated source. Passing this range test is only necessary. It does not produce a sector response. A separately changing geometry or additional independently varying inputs require their own proof.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.pulse_contrast"
.venv/bin/python -B -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_pulse_contrast"
~~~
