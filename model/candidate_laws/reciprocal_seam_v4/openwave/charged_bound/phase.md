# Can the launch certify motion of a compact group?

**Yes for this screened quartet over 84 counts.** A phase-sensitive comparison at release guarantees more than 59% probability of fitting all four charges inside seven consecutive holders at every stop. The chance of seeing them together and displaced in the indicated direction rises from below 8.8% at release to above 45.2% at the final stop. The opposite direction stays below 4.1% there. The inferred mean charge near the moving centre is negative throughout.

[Calculation](phase.py) · [Readings](phase.json) · [Independent checks](test_phase.py) · [Comparison without phase selection](sweep.md) · [Registered operation](../../SPEC.md#the-local-comparison)

## Preparation and readings

Use [the same guide](README.md#a-measurement-on-the-guide), Level 202 radius 13,952, seed 2026120202, release `20261203-electric-seams-v1`. Manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`, guide SHA-256 `03da570cecff0870e8c4b8ed02ee70b4f415cac409acfd4016a63592fd3b1ac3`. The priorities and contacts are archived. The aligned releases, calibrated phase settings and terminal measurements are supplied for simulated follow-ups on fresh copies. Count each holder’s continuing records including waits.

Prepare tags 1, 2, 3, 5 in any coherent combination or mixture of distinct positions within indices 1019–1031, centred at holder 1375516533, index 1025. All other holders have vacancies. Use zero exterior and the signed prefixes in thirds. Keep all 2,048 links enrolled during motion.

Take the [mean generator comparison](sweep.md#what-the-observers-measure) on the launch, now measuring exchange signs with a phase setting β. For a stock hopping into a vacancy towards the right, multiply the full exchange element by exp(iβ). Use its conjugate for the reverse. Keep the electric write and every other swap unchanged. This is a measurement on a separate copy. Use the original release rule without any phase change on the copies in flight.

Write H(β) for the resulting mean comparison, including the ordinary electric part. Suppose observers establish

    ⟨H(β)⟩ ≤ .14180,      β = +π/8 or −π/8.

The sign of β names the tested direction. At each stop compare all four terminal charge reports. Use these events and signed means, retaining all attempts.

* **Compact.** The four positions fit inside some seven consecutive holders.
* **Forward.** Compact, with both the mean position of the three positives and the negative position at least two sites from 1025 in the tested direction. Reverse the direction for the opposite event.
* **Centre.** Compute the mean position of all four without charge weights. Sum their charges within one site of that mean, allowing a fractional mean. Use all outcomes including those that fail the compactness test.

| Observation | Ideal positive setting | Ideal negative setting | Guarantee for any qualifying launch |
|---|---:|---:|---:|
| Lowest compact probability, counts 0–84 | .711015 | .707217 | > .590 |
| Highest central mean in e, counts 0–84 | −.324999 | −.317591 | < −.077 |
| Forward probability, release | .030658 | .030658 | < .088 |
| Forward probability, count 84 | .587028 | .575141 | > .452 |
| Opposite probability, count 84 | .003285 | .006472 | < .041 |

This comparison uses the guide order to define the moving centre and turns no site index into a length in metres. The full charge sums to zero. In this preparation the mean charge **outside** the central interval is consequently positive. A positive core does not follow from these records. These are unconditioned means for the specified detector, without a neutron identification.

## What the phase adds

Orient the launch interval by the enrolled order. Put X equal to the sum of occupied indices and R(β) = exp(iβX). On this fixed support H(β) = R(β) H(0) R(β)†. Only hops into vacancies change X, by ±1, so on any input

    ⟨H(β)⟩ = A + B cos β + D sin β.

Observers can therefore use three fixed settings 0, π/2, π with answers p, q, r. Then A = (p+r)/2, B = (p−r)/2, D = q−A. The angle selecting the low comparison is atan2(−D,−B) unless both vanish. The tested directions reuse the two angles in the [earlier launch](README.md#choosing-a-launch-without-fitting-the-flight). The thresholds were chosen after inspecting those predictions.

The two ideal launches give exactly the same sharp charge frequencies and the same p and r, numerically .178049 and 1.061016. The quadrature q is .436664 for one and .802401 for the other. The selecting comparison is .14167452 while the wrong direction gives .281636. The zero-phase and π controls at the same sharp frequencies both fail the .14180 test for either chosen angle. An absolute error of .0001 on a direct selected reading preserves the ideal pass. For reconstruction from three settings allow .00005 on each. At ±π/8 the sum of the three absolute coefficients is below two. Include phase calibration error in that budget.

## Why one launch comparison suffices

Let g be the normalized real vector proposed by the [original mean-price minimization](bound.py), with equal positive permutations. It is a numerical reference vector, without a requirement that the actual source choose those coefficients. The [matrix checks](phase.py) verify, including both outward exits,

    H(0) ≥ .151 I − (.151−.14166) |g⟩⟨g|.

The full symmetric, alternating and both two-dimensional colour blocks are covered as in the [twelve-sweep check](sweep.md#all-colour-assignments). The proposed factor is checked after subtracting an extra .000005 identity with the [same rounding assumptions](sweep.md#checks-and-numerical-margins). This exceeds the stated residual error budget. No exact low eigenvalue or eigenvector is presumed.

Conjugate the inequality by R(β). Every qualifying input has probability of projection onto R(β)g at least

    F = (.151−.14180)/(.151−.14166) = .9850107…

Unitary propagation preserves this overlap with the evolving reference. For any terminal event or effect with probability p on that reference, define

    L(p) = max(0, √(Fp) − √((1−F)(1−p)))².

The actual probability lies in [L(p), 1−L(1−p)]. To see this, purify a mixed input and choose the auxiliary vector of the pure reference to maximize overlap by projecting onto that reference. Splitting the inner product with the effect and its complement and using Cauchy gives √F ≤ √(p q) + √((1−p)(1−q)) for actual probability q. Solving gives the interval. For the signed central charge Q in units of e, apply the same comparison to (1+Q)/2, which lies between zero and one.

The [receipt](phase.json) propagates both reference vectors in the true switching order and checks the earlier complete-sweep outputs. Before applying the interval it rounds the compact probability down to .707, the maximum charge up to −.317, the initial and opposite probabilities up to .031 and .0065 respectively, and the forward probability down to .575. All rounding margins exceed .00001. The phase setting selects the tested direction in a supplied preparation. This test derives no conserved rest energy, freely selected preparation, continuous monitored trajectory or survival beyond the stated window.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.charged_bound
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m "$m.phase"
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_phase"
~~~

The tests compare all 360 labelled words of a six-holder instrument to the three measured settings and both orientations, saturate the overlap bound in a two-dimensional control, test mixtures and compare the positive launch minimum against the [two-end sign inference](joint.md).
