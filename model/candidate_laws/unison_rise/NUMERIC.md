# Optical service and its error budget

**2a and 2b · Numerical calibration.** At one active local commit
[`step(q,p,du)`](roll.py) uses the current scalar, its optical derivative
and the supplied [Arc](../unison/round_screen/geometry.py) width
δ = √1.5/(3R). It takes 32 classical fourth-order Runge–Kutta substeps for

    q′ = p,    p′ = (3q⁵ − q)/4,    I′ = q²,    I(open) = 0.

The return is the next pair, the **interval integral** I and a halt bit.
There is no age argument. The first commit reaching q² = 8 is discarded
in full. The absorbing return (√8, 0, 0, true) is a service marker. No
subsequent phase reading is available. The repair process keeps its own
stopping rule. A commit outside the positive branch or an extreme input
with |p|δ/32 > 3 also shuts off service. Neither guard fires in these tests.

## Duration and comparison error

The [independent enclosure](test_roll.py) certifies the number of complete
commits before the first discarded one. Their total optical width is the
count times δ, about 0.06147152736 per commit on Level 3 and half on Level 4.
The integral columns sum I up to that last complete commit, rounded to six
decimals. Earlier settlement can shorten the observed record.

| Opening (q,p) | Level 3 count | Total I | Level 4 count | Total I |
|---|---:|---:|---:|---:|
| (1, 0) | 23 | 2.542912 | 47 | 2.761583 |
| (1, 1/8) | 20 | 2.446896 | 40 | 2.446896 |
| (5/4, −3/4) | 37 | 3.486196 | 75 | 3.688784 |
| (5/4, −25/32) | 46 | 3.905469 | 93 | 4.107279 |
| (3/2, −3/2) | 37 | 3.715307 | 75 | 3.914116 |
| (x, −2x/3), x = √(5/3) | 38 | 3.608653 | 77 | 3.819540 |

The last row encloses the exact zero-energy opening as well as its binary64
representation. Both 37-commit releases end before that optical stop.

Additional Level 3 starts (1.01, 0), (1.02, 0), (1.1, 1/8), (1.15, 1/8)
give 22, 22, 16, 14 complete commits respectively. Decimal starts denote
the stored binary64 inputs. For **every complete commit** above, absolute
errors relative to the exact homogeneous equation are below

| q | p | q² | I | running sum of I |
|---:|---:|---:|---:|---:|
| 4 × 10⁻⁹ | 5 × 10⁻⁸ | 2 × 10⁻⁸ | 10⁻⁹ | 3 × 10⁻⁹ |

For the [free transition](ROLL.md#two-readings-of-one-gap) at μ = 5 this
costs at most 5 × 10⁻⁹ radians per commit or 3 × 10⁻⁸ between any two
prefixes. Since q > 4/5, endpoint reciprocal q⁻² errors are below 5 × 10⁻⁸.
If the biased spin holds the mean longitudinal rate μI/δ throughout each
commit, a change in I alters any unit Bloch component by at most μ|ΔI|.
Integrate the difference of the two rotation equations using the norm-one
propagator and a unit input. This compares the same held-rate prescription
on both sides. Continuous biased evolution, noisy ratios near zero response,
spin arithmetic and disturbance of the reference need separate bounds.

The positive equilibrium is q = 3⁻¹ᐟ⁴, p = 0. For the first 96 commits
on both levels the equilibrium check bounds q² and the prefix integral
within 10⁻¹² of their exact stationary values. The (1, 0) preparation has
q″ = 1/2 at release. The frozen unit reference is a changed-law control.

## Independent check of the stop and each returned number

Use four verification intervals per commit, length h ≤ 1/60. Signed
integer intervals on the 2⁻¹¹² grid round outwards. The width encloses
both the supplied binary64 value and the exact chart formula using
δ² = 8π/(3N√3) for N faces. Integer square roots and the alternating
series for π = 16 arctan(1/5) − 4 arctan(1/239) bound the constants.

On each interval let a be the Taylor coefficients of q in t/h. Set
a₀ = q, a₁ = hp, and use ordinary coefficient convolution to compute

    aₙ₊₂ = h²(3(a⁵)ₙ − aₙ)/(4(n+1)(n+2)).

Keep terms through K = 26. Differentiate for p and integrate q² through
degree K−2 for I. To bound the omitted terms in physical t, the series
z = 3(1−10t)⁻¹ᐟ² dominates absolute coefficients. Indeed z starts at
3 with derivative 15, which enclose the tested opening magnitudes.
Coefficientwise z⁵ ≥ 81z and z″ = (75/81)z⁵ ≥ (3z⁵+z)/4. Induction gives
the majorant and convergence on each interval. With r = 1/6 ≥ 10h the
respective absolute tail bounds for q, p and I are

    3r^(K+1)/(1−r),    30(K+1)r^K/(1−r)²,    9r^(K−1)/(60(1−r)).

Carry the enlarged intervals forward without resetting to the numerical
trajectory. The interior lower bound q(0) − |p(0)|/60 − 3r²/(1−r) exceeds
4/5 at every check, so the scalar is strictly convex. Endpoints below the
threshold exclude an interior crossing. The first verified endpoint above
threshold certifies the discarded commit. The comparisons include rounding
of the actual returned floats and the sequential prefix additions. This
certificate concerns these homogeneous inputs and spacings. It establishes
no optical calibration, common clock or physical geometry by itself.

Run `python -m model.candidate_laws.unison_rise.test_roll` from the repository
root to print the counts, integrals and maximum errors in the table order.
