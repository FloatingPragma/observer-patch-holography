# Can observers time a flight using an earlier choice?

**2a · Signal.** L makes an earlier signed intervention. R or S reads a later mean, retaining every source outcome. At the earliest sensing mark the ideal response is zero in every scalar scan while the real two-point comparison exceeds .05. A nonzero vacuum overlap alone would give a false arrival.

**2b · Clock and range.** One transverse electric scan per link determines both planar range and clock lead. Independent reciprocal scans predict the change in delay when the fourth-power sign reverses. At R the change is .25734, at S it is .21219. One fixed switching delay fails this test.

[Signed means](seam_flight_source.json) · [Inverse](seam_flight.py) · [Ranges](seam_flight.json) · [Polynomial check](seam_flight_audit.py) · [Finite spin example](seam_flight_spin.py) · [Tests](test_seam_flight.py) · [Lean identities](SeamFlight.lean)

## What is measured and supplied

These are calculated linear responses on the enrolled regular planar limit of Reciprocal Seam v4. The same [real electric controls](seam_window.md) are used, with a two-level probe whose basis can rotate between controls. The common rest comparison, local clock scales, fixed transverse orientation, filter addressing, positive constant gain within each scan and repeatable preparations are supplied. The scans use local write counts with different rates for L, R and S. No initial synchronization or measured three-dimensional range enters the inverse. The work contains no archived Level 202 clicks.

With source P, detector D and kick exp(iλP), the derivative at zero of the unconditional mean of D is −2 Im ⟨DP⟩. In a series of small source operations these derivatives add. No choice of final source outcome is needed.

* For an equal-time electric sum X, the group commutator of two spin-controlled phases along x and y starts with −2iu²σ_z X² beyond the identity. The commutator of the cyclic variants starts with −8iu⁴σ_z X⁴. Initialize the probe along positive z, difference opposite words, and trace both probe components. Compare the lower powers separately to subtract internal contractions.
* At fixed smooth spatial averaging take the regular limit so that a finite sequence on adjacent writes tends to the same-time comparison. Only then shrink the local aperture. The detector moments come from varying the strength of a Weyl comparison. The derivative estimates can require many independent trials.
* In a [separate finite control check](seam_flight_spin.json) at one centre, the leg has radial measure exp(−r)dr and lag 1/2. For overlap w = 1/(1+i/2) the normalized sum of the two Wick channels has derivative −2 Im(w²+2w⁴) = 3.7376. Four and sixteen real spin-controlled gates, at strength 2⁻¹⁵, return 3.73759993. This checks the unselected intervention on one radial test. There is no finite gate or sample budget here for the full arrays.

## The local one-way comparison

Take the Wick square of a transverse electric derivative in disjoint apertures. Use six convolutions of a centred box of width h = 1/8 at each end. Let c be the twelve-box autocorrelation and ρ the unknown range. The two-point kernel is the inverse cube of ρ²−(T−i0)². Differentiating the scalar cone twice with respect to ρ² and halving gives the signed profile

    π/8 × (3c/ρ⁵ + 3c′/ρ⁴ + c″/ρ³)(T−ρ).

The sampled scalar pulse reproduces the first two moments at every fractional delay. Its Fourier transform is sinc¹²(hE/2), so all nonzero sampling harmonics and their first two derivatives vanish. Differentiating the moment identities gives, for measured time T+d and normalized signed moments m₁,m₂,

    d = m₁,       ρ² = 3(h²+d²−m₂).

The negative lobes matter. The first moment of the signed response measures the clock lead even when every sensitive sample is at a positive delay.

| Receiver | One-way range | One-way clock lead | Reciprocal range |
| --- | --- | --- | --- |
| R | 3.25 ± .000116 | .023438 ± .000050 | 3.25 ± .000009 |
| S | 4 ± .000436 | −.03125 ± .000213 | 4 ± .000010 |

The local source reader integrates two independent planar transverse legs. All 50 samples agree with rational polynomial bounds within 10⁻⁹. For identical normalized nonnegative smooth apertures of radius ε the squared Fourier factors cost at most ε²E². The pair density is bounded by E⁵/120 by convolution of the two angular bounds r²/2. Integrating against twice min(1,(16/E)¹²) bounds the response error by ε²16⁸/160. At radius 2⁻²⁶ this is below 6 × 10⁻⁹, leaving at least 3 × 10⁻⁹ for further error within the 10⁻⁸ budget. The bound assumes the indicated aperture and calibrated continuum comparison.

## The depth comparison

Real square and fourth-power filters on the [same patch](plane_motion.md) have multipliers cos(aq) and sin(aq)/q. At fixed planar momentum p the latter's inverse time kernel for positive a is half the modified Bessel function I₀(|p|√(a²−t²)) inside |t| < a and zero outside. Differentiate in a for the cosine. Use a smooth spatial frequency cutoff before implementing these real controls. The source and receiver intervals have half-widths |a|+3h and |b|+3h. All scanned pairs leave at least 7/32 between them. An arrival centred on the purely normal distance |a−b| has insufficient separation for this method.

The [generator](seam_flight_source.py) integrates the two planar channels separately. Their sum gives the pulse πc(T−r)/r with r² = ρ²+(a−b)². The half-sum of the opposed scan centres gives r, the half-difference gives d under reciprocity. Omitting the fourth-power term gives the harmonic mean of the two reflected ranges. The baseline and two single-filter scans at R and the baseline at S determine both planar ranges and effective magnitudes .5000 and .8750. All eight remaining range checks agree. A common reflection is undetermined.

All 600 samples agree with the independent polynomial calculation within 5.1 × 10⁻⁸. A smooth spatial passband through |p| = 128 costs at most 2∫₁₂₈^∞ E(16/E)¹² dE = 1/20971520. The inverse allows 2 × 10⁻⁶ per sample including further approximation errors. The wide controls can be costly and can overlap spatially. This establishes the effective pulse timing in the tested filter family. Material transit between off-plane homes and the same calibration on an irregular sphere remain open.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
d=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
for j in seam_flight_source seam_flight seam_flight_audit seam_flight_spin
do
    .venv/bin/python -B -m "$m.$j" | cmp - "$d/$j.json"
done
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true "$d/test_seam_flight.py"
(cd Lean && lake env lean -DwarningAsError=true "../$d/SeamFlight.lean")
~~~
