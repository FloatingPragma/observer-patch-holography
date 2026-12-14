# Can the clocks and a pressure limit decide the area zero?

**Yes with an additional pressure bound. The dominant energy condition alone still admits both calibrations.** The full change on 0–16–12, read with zero area offset and the proposed proper energy, forces over 58% of active mass into the last .004% of areal radius. Somewhere there the tangential pressure must exceed 95% of the energy density. A directional survey can test this without a clock outside the source. A second test uses just the fraction of the five-count flat reply spent waiting.

[Calculation](dominant_rim.py) · [Receipt](dominant_rim.json) · [Checks](test_dominant_rim.py) · [The two calibrations](strength_sweep.md) · [Pressure at 1%](interior_stress.md)

## 2a · Time the same change as the source measurement

Use the Level 1 follow-up, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. Apply the [paired experiment](../row_27/paired_lapse.md) to the full uniform preparation. Observer 0 sends independent tags 2²⁹ continuing records apart. Observer 12 first distinguishes them from blanks at 3 and 536,870,915. Use fresh trials including both outcomes of the first match. The first match rate is .49359. The second is .50006, with .22927 from first hits and .27079 from first misses, per launch. Omitting the first measurement gives .50034. Blank marginals are 1/3. A scalar recurrence independently checks the native propagation. These are simulated probabilities. A frequency error at most .0001 per setting preserves the distinction from blank and the effect of omitting the first test. This is a supplied long horizon, with fresh copies for earlier tests. Each arrival is an ensemble result.

The reference gives the same interval. Require stationary proper tick gains fixed across preparations, unchanged flat reference lapse, physical arrivals in the reported one-count bins and at most eight receiver counts of total delay change per trial. Then for centre 0 and rim 12 the [paired bound](../row_27/paired_lapse.md) gives z=N(1)/N(0) < Z=1+3.353×10⁻⁸. The material record alone supplies no lapse.

## 2b · Consequences in a shared static geometry

Take the [full-strength identifications](strength_sweep.md#2b--a-test-in-the-shared-geometry-or-objective-reality) with **zero offset**. In particular require a common proper volume, the same area gain and absolute zero, the action excess at 16 in rim tick units as the entire proper source energy, a flat reference and the calibrated Einstein contractions with zero background. Include support and apparatus. For flat radius L in ticks the [reference reply](echo_energy.md) in (4,5] with at most two ticks outside radial propagation gives L>1. From the [two measured contrasts](lapse_volume.md) and repeat at .0001 error per endpoint frequency,

    I = ∫₀¹3x²/y dx > 1.22895,      J = GE/R > .7143 L.

Here x=r/R, R the changed rim radius, y=dr/dℓ positive for radial proper length ℓ, I the volume relative to a Euclidean ball of radius R. The second inequality uses π·.1304/(.934·.614)>.7143. The geometry and energy identifications are open.

Use a regular static spherical ball, N(0)=1, N≥1. With the [stress conventions](interior_stress.md) let s,p,t be rest density, radial and tangential pressure in units of 1/(4πGR²). Impose s≥|p|, s≥|t| and p(1)≥0 on the interior side with no omitted surface stress. A smooth join to static vacuum without a surface source gives p(1)=0. No distant observer or exterior measurement is used. Require absolute continuity of the integrated quantities, including all transition layers.

### A bound at the rim

Write A=xy(log N)′, h=y(1) and m=x(1−y²)/2. The [spherical identities](local_pull.md#a-length-bound-and-two-other-inputs) give

    x²s=m′=(1−y²)/2−xyy′,    x²p=yA−(1−y²)/2,
    2x²t=xy(A′+y′)+A²,        J+h=∫₀¹ H(1/y) dx,    H(v)=(v+1/v)/2.

In particular y≤1 and N/y is nondecreasing. For λ=1 or .95 set c=1+2λ, F=A+cy and f(h)=1/(2h)+(c−½)h. Then

    F(1)≥f(h),     xF′=[λ(1−y²)−A²+2x²(t−λs)]/y.

For λ=1, F starts at 3 and cannot exceed √10. Wherever F≥√10, A²+y²≥F²/10≥1, so F′≤0. Thus h>.185 and 1/y≤z/h<5.5 everywhere.

Consider only the final d=.00004 of radius. Let B(1)=0. For λ=.95 try the hypothesis B(.95)≤.001 where

    B(λ) = ∫[1−d,1] x (t−λs)₊ / y dx.

Integrating the F bound inward gives F≥f(h)−5.5d/(1−d)−2B(λ) throughout this interval. In particular F>2 and x(log N)′=F/y−c>−1, hence N(x)≤Z/(1−d) there. Somewhere in it (log N)′≤(Z−1)/d by the endpoint clocks and N≥1. At this point A≤(Z−1)/d. Use monotonicity of N/y from the centre up to that point to obtain, on **all** x≤1−d,

    1/y ≤ b(h) = cZ / [(1−d)(f(h)−δ)],
    δ = .0011 for λ=1,     δ = .0031 for λ=.95.

This uses 5.5d/(1−d)+(Z−1)/d < .0011. No assumption of a monotone lapse is needed.

### Eliminate unknown profiles

The last shell contributes less than 3d·5.5 to I and 3d to J+h. Thus

    1.22895 < b(h)+3d·5.5,     J ≤ H(b(h))+3d−h.

For λ=1 the first bound requires h>.2915. For λ=.95 it requires h>.3073. The right side for J decreases above the respective threshold. Indeed f≥√(2c−1), b≤1.35 and b′≤2.3 there. When b′ is positive the derivative of H(b) is at most 2.3(1−1/1.35²)/2<1, and b≥1 on the required interval. The [rational endpoint checks](dominant_rim.py) now give three tests.

* **Waiting.** For λ=1, J<.72981. Thus L<1.022 and more than 1.956 counts of the flat reply must be outside propagation, including formation, forwarding, detection and all waits. An independently established delay ceiling of 1.95 would exclude this calibration. A lower bound L≥1.022 from a separate ruler would also suffice.
* **Mass concentration.** At h=.315 the upper bound on J is below .7143. Hence h<.315. Since b increases up to .315, the fraction of m(1) in the last shell is at least (b(.315)⁻²−.315²)/(1−.315²)>.58. Its mean density in areal volume exceeds 4800 times the whole mean.
* **Directional pressure.** For λ=.95 the J bound is below .7143 even at h=.3073, contradicting the action. Thus B(.95)>.001. Since t≤s, over 2.74% of proper energy lies where t>.95s. To test the required excess, average the two [boosted readings](directions.md) along a tangent with time and space components 5/3 and ±4/3. Their mean is q=(25s+16t)/9. Integrating over the whole proper ball gives

      ∫ (q−67s/15)₊ dV / ∫ s dV ≥ 16(1−d) B(.95)/(9J) > .00243.

  Take the positive part before averaging over regions. A survey needs proper weights and sufficient resolution of the contributing layers, or an independently proved material bound including the apparatus. Averaging opposing stresses into a single bin could hide the excess.

## Controls that pass the actual timing comparisons

The receipt gives two series at L=1.001, with zero offset and with a Planck time per tick, and one Planck series at L=1.35. Keep the offset, gain and tick unit fixed for each series. Use the nominal I and J for both the 1% and full preparations. These are existence checks, **not** an identification of radial structure from colours.

Let K=2⁴⁸, a=10⁻⁶ and u=(1/h−h)/2. Use

    y=Y+(1−Y)(1−x²/a²)₊³−(Y−h)xᴷ,        A=u xᴷ.

Integrate (log N)′=A/(xy) from zero. The centre is regular. At the rim p=0 and the lapse and radius match the vacuum first derivatives in proper distance. The density may jump. Choose Y within 10⁻⁶ of 1/I and h within .00002 of H(I)−J, with .29<h<Y<1. The error of ∫3x²/y from 1/Y is at most (a³+3/(K+3))/.29², below 10⁻⁶. At fixed h this integral decreases strictly in Y and the endpoints bracket I. Along the resulting continuous curve the error of ∫H(1/y) from H(I) is at most (10⁻⁶+a+1/(K+1))/(2·.29²), below .00002. Hence the two h endpoints bracket the energy. This proves simultaneous existence without relying on numerical quadrature of the narrow layer.

Since −xy′≥K(Y−h)xᴷ≥A, both radial bounds hold. The tangential identity gives t≥−s/2. To prove t≤λs use K h[c(Y−h)−u]≥u², checked on the extreme corners of each rectangle. This makes yxF′+A² nonpositive. The zero-offset examples use λ=1. The Planck examples even satisfy λ=½. All allow very steep density gradients.

Finally log z≤u/(Kh)<2.5×10⁻¹⁴. The one-way radial optical time in rim ticks is L(R/R★)∫z/(Ny) dx, within .00004 of L(R/R★)I by the same bounds. In the [sampled relay](echo_energy.md#how-sampling-changes-the-answer) place 16 at optical distance .9995 from 0 for each trial. This is a supplied placement. Give its ticks times kr with 1≤r≤z in rim units. With aligned starts, let it sample at kr and send on at kz. The difference stays below .00002 through 2²⁹+4. The remaining leg to 12 lies in (.001,.38). Both directions reach 16 in the next bin. A send at 0 starting at n waits one tick for an even start, then reaches 12 in bin n+3 for even n and n+2 for odd n. A send by 12 at zero reaches 0 in bin two. Replies at 2,3,4 give 5,5,7. Even the L=1.35 Planck case needs less than 1.651 ticks outside propagation in the flat trial.

Thus neither the finite clock comparison nor the dominant energy condition selects an area zero. The additional stress or delay comparison could reject a joint calibration. Other offsets, nonstatic readings, different tick gains or another action-to-energy correspondence remain open. No stress, physical area, absolute strength or bend was obtained from these records.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.dominant_rim"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_dominant_rim"
~~~
