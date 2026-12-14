# When a volume comparison forces a clock shift

**One measurement can replace an assumed lower limit on every interior radial spacing.** If observers establish a proper volume excess and a bound on their centre-to-rim clock ratio, a radial null inequality gives a lower bound on exterior mass length. Even without that clock measurement, a calibrated vacuum annulus would force a single centre-to-outer clock shift. The v4 tag experiment tests one proposed identification of the inputs.

**[Add the energy and a timed reply](echo_energy.md)** to test the same interpretation with a held light direction. [Comparing the two visits](modular_current.md) identifies a local response that averages away.

[Calculation](lapse_volume.py) · [Numbers and input hashes](lapse_volume.json) · [Finite proof in Lean](LapseVolume.lean) · [Checks](test_lapse_volume.py) · [Two sends](../row_27/tag_intervals.md)

## What the finite implication needs

Use a regular static spherical reconstruction with increasing area radius r, proper radial length ℓ and lapse N. At rim R write x=r/R, y=dr/dℓ>0, y_R=y(1), z=N(R)/N(0), h=1−y_R² and μ=hR/2. This μ is a geometric mass length. The radius comes from a proper area measurement. A different comparison must give I, the proper volume inside the rim divided by 4πR³/3.

Assume the central lapse is minimal, and N/y never exceeds its rim value. The latter follows for example from [the radial identity](../row_27/exterior.md#what-two-directions-give)

    (log(N/y))′ = x (u+v)/(2y²),

where u and v are R² times the orthonormal time and radial Einstein contractions, prime means derivative in x, and u+v ≥ 0 is radial null convergence. No separate pressure sign is required. To use this as evidence for gravity, establish the ordering independently or derive it from [the directional balances](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1160-L1198) on the same observer survey. An assumed Einstein solution is a control.

At every shell 1/y ≤ z/y_R. Hence

    I = ∫₀¹ 3x²/y dx ≤ z/y_R,       h ≥ 1 − (z/I)².

The [Lean proof](LapseVolume.lean) applies to any nonnegative normalized weights, for example exact shell averages with weights Δ(x³). Account for errors if replacing averages by samples. A lower limit for I and an upper limit for z suffice. This removes the independent interior slope floor in the [earlier bound](finite_surplus.md#when-would-the-exterior-respond).

Now assume the [vacuum comparison](../row_27/exterior.md) between R and 2R, including zero background and no unaccounted boundary shell. Put Q=N(2R)/N(R). Since (2Q²−1)y_R²=1 and z≥1,

    2 [N(2R)/N(0)]² = 2(zQ)² ≥ I²+z² ≥ I²+1.

This prediction uses no measured z. A centre and an outer observer need to compare only the intervals between two identified pulses in common proper units. It fixes a lower limit even when the interior radial profile is unknown.

## Can the Level 1 readings serve as those inputs?

Take the [measured entropy contrast](finite_surplus.md#two-readings) on the Level 1 follow-up, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. For this test only, identify 0 as centre and 12 as rim. Keep these holders distinct from the Level 202 observers. Two hypotheses for the same flat reference at matched volume illustrate the precision needed.

1. Treat **only** the long-path [reciprocal contrast](prompt_balance.md) as the whole area times η, with zero offset. Then I=(C_uniform/C_reference)^(3/2). At ±.0001 per tag or blank rate take .0003 off the numerator and add it to the denominator before taking the power. This does not require the [short links](../row_27/reciprocity.md) to measure beam area.
2. Use the [finite entropy ceiling](finite_surplus.md#what-is-sufficient-to-force-curvature) with net surplus d and independently known ηA★. Then I ≥ (1−d/(ηA★))^(−3/2). Illustrate with d=.04450 nats, zero additional slack and the **supplied** scale ηA★=.61301115. An unknown additive area offset invalidates this numerical scale.

On the same preparations [two colour tags](../row_27/tag_intervals.md) sent 128 counts apart first register 128 counts apart. Only if the equal-phase signals mark the same static propagation delay, perturb the geometry negligibly, use equal proper ticks and locate each arrival to one bin does this give z ≤ 129/128. The phase control fails a more general identification. The signal changes the preparation. Its interpretation as light remains a hypothesis.

| Input hypothesis | I at least | h at least with z cap | Q at least | Centre to 2R interval ratio without z cap | Minimum outward bend at sine 1/2 |
|---|---:|---:|---:|---:|---:|
| Long contrast | 1.22895 | .32751 | 1.11512 | 1.12034 | .06695 rad |
| Supplied ceiling scale | 1.11968 | .18983 | 1.05695 | 1.06152 | .03881 rad |

The [exterior implications](finite_surplus.md#what-the-two-rows-still-require) use Q and bend on the **same** direct, outward, nonturning R to 2R ray. The bend and Q columns use the z cap. A test body released at rest at 2R would have inward area-radius acceleration h/(8R) on its proper clock. No observer at 2R has been identified on this preparation. The readings in the table are conditional predictions. OW-26 still requires an independently normalized source and strength, OW-27 the geometry and light identification on the tested source.

## A lower bound on the radial tension that would be required

There is an independent check that needs no exterior. Assume nonnegative enclosed geometric mass so U=1/y≥1. The [other radial identity](../row_27/exterior.md#what-two-directions-give) gives

    log z = ∫₀¹ (U²−1)/(2x) dx + ∫₀¹ x v U²/2 dx.

At fixed I≥1, the first integral is minimized by U★ = max(1,c x³) with c=I+√(I²−1). Indeed ∫3x² U★ dx=(c+1/c)/2=I. Subtract the integrals and apply the pointwise tangent inequality to U². Where U★=1, U−U★≥0 and U★/x ≥ c x². Elsewhere U★/x = c x². The difference is thus at least c∫x²(U−U★)dx=0. Integration gives the minimum (c²−1)/12−(log c)/6, increasing in I.

With v≥0 the rim clock ratio would therefore exceed **1.1282** or **1.0570** respectively. Both exceed the allowed 1.007813 on the proposed clock reading. Keeping the geometric interpretations instead would require the signed second integral to be below −.1128 or −.0477. These are tests of a joint hypothesis. They establish no actual tension. [A second pressure bound](clock_source.md) uses a monotone lapse and works even without a sign for the enclosed mass. It gives a comparison between a static observer and an observer boosted radially on the same surveyed region.

## Same volume and clock, different gravitational pulls

Take the nominal I=1.233916 from the first hypothesis. Let D=5(I−1)/3, k=128 and a=((1+D)²−1)/(2k). Two synthetic interiors have that I and z=exp(a)≈1.003646.

* U=1+D x² and log(N/N₀)=a xᵏ obey radial null convergence. The radial derivative of the log lapse matches the vacuum value h/[2(1−h)] at x=1, with h≈.482324. Negative radial stress is allowed. Q≈1.21072.
* U=1+105(I−1)x²(1−x²)²/8 and log(N/N₀)=a(2x²−x⁴) join a flat exterior. The clock is still slowest at the centre. N/y already exceeds its rim value at half radius. Q=1.

The second control shows why the radial condition cannot be inferred from the two scalar measurements. Neither profile was used to fit a v4 observation.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
python -B -m "$p.lapse_volume"
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_lapse_volume"
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/LapseVolume.lean)
~~~
