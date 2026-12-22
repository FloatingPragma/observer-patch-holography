# A conditional four-dimensional decoder and its ambiguity

**2a → 2b.** This [decoder](bulk.py) takes the actual amplitude and timing reports from the [five-echo history](records/series/). It predicts regularized field correlations on ten legs in three latitude configurations under a de Sitter interpretation. The [output](bulk.json) also contains the static-cylinder description of the same data. Neither the inferred depth nor the metric scale has an independent detector here.

## Inputs and transfer

1. Home 0 and relay 15 verify the same sealed active history. Use the [two local clock readings](NEIGHBOURS.md) at each actual send, receive and return. Use the angle χ inferred from the initial radial crest difference. The optical transfer identifies these directions with points on a unit equatorial sphere. The dipole geometry and the finite detector are approximations.
2. Take the measured [five zonal powers and energies](READINGS.md) from the impulse response. Assume the isotropic quiet Gaussian reading and extend the square and fourth kernels using [the equatorial theorem](LATITUDE.md). Swap rate and position for a second estimate. The [complete graph calculation](PAIR.md) checks the spatial approximation on conditional finite covariances.
3. Assign a signed latitude ψ to each proposed reading. With a unit bearing n its three-sphere direction is N = (cos ψ n, sin ψ). A pair then has X = N·N′ = cos χ cos ψ cos ψ′ + sin ψ sin ψ′. All readings away from ψ=0 are predictions. No extra site has been appended to the journal.
4. Adopt the [half-circle modular convention](INTERVAL.md) as a proper clock. In units of a common radius L take T = τ/L from the locally inferred phase, η = 2 atan(exp T) and sin η = sech T. This yields

       ds²/L² = (−dη² + dψ² + cos²ψ dΩ₂²)/sin²η
              = −dT² + cosh²T (dψ² + cos²ψ dΩ₂²).

   The coordinates (sinh T, cosh T N) have Minkowski norm squared one and induce exactly this metric. With the common proper calibration the geometry is de Sitter in three spatial dimensions, with curvature 1/L². No measured number here fixes L in physical units. One version is not a fixed increment in T.

For a dimension-one conformal scalar the two endpoint conversion factors multiply to g = sech T sech T′. Use a positive-frequency filter in the optical chart, s/R=1. Let z = 1 + i(η′−η). The ideal filtered covariance in units 1/(4π²L²) is

    g Σ_{N≥0} exp[−(N+1)z] U_N(X) = g / [2(cosh z − X)].

The filter regularizes the optical spectrum. It is not an additional physical time lag. The reader uses the fitted energy sums in the exponential, the square for even equatorial parity and the fourth power for odd parity. Retain complete bulk degrees through four. Report each complex number as [real, imaginary] for the stated time orientation.

## What the comparison resolves

For the first outbound leg the phases are −0.9010 and −0.6140. With equal 30° latitudes the reconstructed filtered correlation is 0.44702 − 0.20875i. The ideal degree-four prediction is 0.44667 − 0.20837i. The full ideal series gives 0.44796 − 0.21897i. Over all ten legs and three latitude choices the largest absolute departure from the ideal finite sum is 0.000965, including the detector swap. The ideal omitted tail reaches 0.0181 in this comparison. Neither number includes calibration error or the effect of a different clock. No measured off-equator correlation entered the fit.

**An exact ambiguity.** For each endpoint take any smooth positive scale Ω. Change the optical metric by Ω², multiply the reconstructed scalar by Ω⁻¹ and its detector gain by Ω. Count ticks at the old rate per optical time by dividing the instrument rate per new proper time by Ω. The measured outputs, null paths, local thresholds and comparison order are unchanged. At the equator a latitude-independent Ω gives the same cancellation for the normal derivative with weight two. Since each causal instruction depends on earlier outputs, induction preserves every later feedback decision and its stop. This argument applies to conformal signals with adjustable readout laws. It does not extend to an independently calibrated transported clock or to a known massive probe.

For Ω=1 the interpretation is static. For Ω=csc η it is de Sitter in the chosen units. In the [numerical output](bulk.json) dividing by g recovers the static predictions to within 1.2×10⁻¹⁶. This is an algebraic check of the ambiguity, not evidence favoring either geometry. The proper-rate, common-unit and free-motion hypotheses are the missing comparisons. Even in the restricted clock family the [measured placement](WIDTH.md) and [two local hands](NEIGHBOURS.md) leave conflicting range calibrations.
