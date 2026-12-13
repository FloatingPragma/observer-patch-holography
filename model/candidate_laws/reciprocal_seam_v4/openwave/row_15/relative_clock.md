# An internal beat on ten occupied holders

**The two stationary preparations have a relative frequency of .233284 radians per sweep modulo a turn.** A local exchange test six sweeps later agrees with this reading. Their mean duration prices differ by −.062105 radians per sweep. Removing all costs of the two end links reverses the latter sign. No common assignment of fractions of the local costs to the body can reproduce the beat.

[Readings](relative_clock.json) · [Propagation](relative_clock.py) · [Tests](test_relative_clock.py) · [Preparation and wiring](../row_13/steady_pair.md)

## A clock with the same stock and exposure in both arms

Use the two calibrated lines A and B of the [ten-holder experiment](../row_13/steady_pair.md) in that order. Holders 1557806147 through 1557806862 count four continuing records including waits per sweep. The Level 202 wiring comes from radius 7,904 of release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are simulated follow-ups on the supplied guide with zero exterior, parked faces and coherent electric writes. The lines differ in their calibrated reflection signs. Neither is presumed to be a neutral or a charged nine.

Use two matched copies. Write Aⱼ and Bⱼ for the two preparations after j visits. Coherently compare two timings

    arm a = Aⱼ ⊗ Bₖ,      arm b = Aₖ ⊗ Bⱼ.

Measure the plus port with phase z. Its rate is ‖a + z b‖²/4 = (1 + Re(z r))/2, with r = ⟨Aⱼ|Aₖ⟩ ⟨Bₖ|Bⱼ⟩. Read z = 1 and i on separate trials. Each arm gets the same total visits of each kind. Any scalar price common to the two lines at a given visit drops out, even if it varies by visit. The coherent timing control, matched parking phases and erasure of distinguishing delay records are supplied. A remaining perfect arm mark flattens both ports to 1/2. All probabilities are per prepared trial, stored in units of 10⁻⁹.

At j = 0, k = 4 the two lines return to their rays. Thus r = exp(−iδ) measures their phase difference δ, with no absolute phase standard for either guide. Its short representative lies in **(.23325,.23332)**. Reversing A and B conjugates r. At k = j+1 ask which constant rate best approximates advancing the extra visit on A instead of B. For a lift δ + 2πn of the sweep difference maximize

    [1 + Re(r exp(i(δ + 2πn)/4))] / 2.

This minimizes the squared distance between the phase-aligned arms. For **each** starting count j from 0 to 3, n = 0 mod 4 beats all other residues by over .176 per attempt. The same choice therefore wins for any mix of origins. This nearest-phase convention leaves shifts of 8π per sweep. For example, if the absolute difference is bounded by the sum of native generator norms, at most 4×172/108 + 9π/2, only the short representative remains. The 172 is the largest sum of squared cuts. This convention and window are extra assumptions. Integer returns alone permit every turn, and this test does not determine a unique unwrapped source generator.

## Can the companion account for the difference?

At the start of each visit on fresh copies, read the nine squared cuts in thirds of e, each divided by 36 for a binary frequency. On other copies read the odd sign of each active exchange with its write. Every link activates once. The 36 electric rates divided by three and nine odd rates multiplied by π/2 are the 45 contributions to the [duration price](../row_13/steady_pair.md#what-the-holders-do). They sum to 3.006056 on A and 3.068161 on B. Both are sweep lines so the mean net change of any fixed start observable over a sweep vanishes.

Let dᵢ be each contribution on A minus its counterpart on B. Assign a fraction wᵢ of each to the body, independently by link, visit and type, using the same assignment for both lines. The putative gap is Σ wᵢ dᵢ. Omitting both end links gives +.028499. Allowing all wᵢ in [0,1] gives a gap between **−.141 and .079**, by summing negative and positive differences separately. Even allowing arbitrary signed weights in [−1,1] gives magnitude below **.219** by summing absolute differences. The shortest observed gap exceeds that bound by .014, so no choice of turns rescues these assignments. This excludes a particular identification of the two readings. A phase from ordered noncommuting visits need not equal the average of their generators. State-dependent assignments, new observables and the cost of a reference apparatus are outside this bound.

## A prediction without timing arms at the detector

At release, holders 1557804672 and 1557804864 test the odd exchange on link 2. Let a, b, x, y be the rates on A, B, (A+B)/√2 and (A+iB)/√2 in the supplied phase convention. Put c = (a+b)/2. At six sweeps on the sum preparation the forecast from a proposed phase gap t is

    f(t) = c + (x−c) cos(6t) + (y−c) sin(6t).

This follows by linearity of the two-by-two effect, since the relative amplitude becomes exp(6it). The timing comparison predicts .284350. Direct propagation through the original motion gates for 24 counts gives **.284350**, with no intermediate measurement or return condition. Erasing the preparation coherence gives .219413. Substituting the duration gap gives .181266. Any nonnegative allocation above predicts below .2381 and even every signed allocation predicts below .282. The fitted expression increases on [−.219,.219] since (y−c) cos(6×.219) exceeds |x−c|. This delay checks the sweep frequency independently of any lift. The link was selected exploratorily, with six sweeps withheld from the timing calibration.

Allow 10⁻⁵ absolute error per binary probability including calibration, launch and rounding. The port overlap error is at most e = √8 × 10⁻⁵ and angle error at most asin(e) at unit visibility. Comparing adjacent port scores costs at most e + asin(e)/4 in margin. The price bounds include 2×10⁻⁵(36/3 + 9π/2) error. At fixed angle interpolation costs under four probability errors. The ideal angle derivative of a binary effect at six sweeps has magnitude at most three, so the forecast and direct rate agree within .00014 including angle uncertainty. These numerical statements assume the [stationary lines and native motion calibration](../row_13/steady_pair.md#selecting-and-checking-the-two-lines). The beat identifies a collective relative excitation on this guide. Neither an individual baryon mass nor a physical unit of time follows.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_15
.venv/bin/python -B -W error -m "$p.relative_clock"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_relative_clock"
~~~
