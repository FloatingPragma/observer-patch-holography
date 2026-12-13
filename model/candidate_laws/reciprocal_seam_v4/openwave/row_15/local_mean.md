# Which part of the conserved price can the localized launches read?

**A single comparison with a randomized reference recovers a calibrated component of the conserved duration price on the original launches.** Every coherent compact input reads lower than every classical mixture of the sixteen sharp central splits by more than .00749 radians per four counts. A coherent sum of just two splits can erase that ordering. Even within matched preparations the N minus P difference can have either sign.

The component is the exact least-squares projection onto the neutral exchange readings and both one-sweep quadratures, with equal trace weight on the whole signed inventory. The choice of readings and trace weight specifies the resolution of this instrument. The remaining conserved part can contribute on the same launches. The comparison supplies no bound on its size there and no binding threshold or individual rest mass.

[Predicted records](local_mean.json) · [Calculation](local_mean.py) · [Checks](test_local_mean.py) · [Reference preparation](stationary.md) · [What the contacts price](residual.md)

## One signal and one reference

Use the [same twelve holders and 22 preparations](free_beat.md) from 1557806156 through 1557806862. Four matched continuing counts including waits make a sweep U. Both vacancies and the companion are mobile. The exterior is zero, the faces are parked and all electric writes accompany the exchanges. These are simulated follow-ups on Level 202 radius 7,904, release `20261203-electric-seams-v1`. The receipt identifies the manifest and both calibration records.

Keep the signal localized at preparation. On a separate copy randomize the charge layout and the colour and neutral orders as in the [neutral comparison](companion_shift.md). Each of the original 22 inputs and their entire span has the sector weights (1/3, 1/2, 1/6) at K = (0, 1/3, 1). They are proportional to the sector dimensions, so the randomized reference is the normalized identity. Equivalently choose K with those probabilities and randomize within it, retaining K for the price subtraction.

1. Coherently compare one sweep on the signal against one sweep on the reference. Give the first arm phase z. The other copy waits in each alternative. Recombine and retain both ports s = ±1. Route control, copies, phase calibration and matched bypasses are supplied.
2. Discard the signal after the port comparison. Wait any number of complete sweeps of the reference. On fresh trials take the [electric and exchange test](stationary.md#prepare-and-record-two-answers) to estimate its duration D in radians per sweep. Subtract the reference sector mean D₀(K) = 52/27 + π(34/3 − K)/4 and multiply by s. Average over **all** trials.
3. Multiply this signed average by 2.000440684 and add 10.565622166. Use z ≈ .999999996 − .000094361 i. These constants come from the reference calibration below. No compact or split reading enters them.

For signal mean u = ⟨U⟩ and full dimension n = 415800, the unnormalized reference in port s after forgetting the sector choice is

    [I + s Re(z u U†)]/(2n).

Indeed, the two-copy comparison uses (z U⊗I + s I⊗U)/2. The reference in each port commutes with U, including when restricted to each K. Its mean D therefore equals its mean of the [conserved duration](../consensus/lapse.md#the-finite-action-and-a-conserved-part-of-its-derivative) P obtained by retaining the full equal-phase blocks of D. This step needs no assumption about the time for a localized release to equilibrate. With τ the normalized full trace and c = τ((D−D₀)U), the signed centered average is Re(z u c*). The signal can also wait any number of free sweeps before the comparison since its u is unchanged.

A common constant phase on both sweeps cancels. Marking which copy moved destroys the interference and makes the signed centered average zero for every launch. The [tests](test_local_mean.py) include both controls. Measurements of u on separate copies using the [one-sweep ports](phase_price.md) together with the calibrated c predict the same comparison. The deposited joint predictions use this factorization.

## Which price component this gives

Use normalized trace as the inner product on Hermitian readings. Let A = (Re U, Im U) and μ(K) the two means of A within each neutral sector. Write w for the sector weights above and μ for their weighted mean. The [one-sweep trace calculation](residual.md) determines c and each μ(K). Two more reference settings determine t = τ(U²). Comparing two sweeps against a bypass, the plus rates at phases 1 and −i are .5000544402 and .4999066224 respectively.

The covariance matrix G of A − μ(K) and the two coefficients β are

    G = ½ [[1+Re t, Im t], [Im t, 1−Re t]] − Σₖ wₖ μ(k) μ(k)ᵀ
    G β = (Re c, Im c)ᵀ
    β ≈ (.186254234, .166005319).

The unique projection of P onto the real span of I, K, K², Re U and Im U is

    P₁ = D₀(K) + β·(A − μ(K)).

Indeed D₀ is the trace mean within each K. The additional two centered readings are orthogonal to all functions of K. They commute with U, so their inner products with P equal those with D. The two displayed equations then make the residual orthogonal to all five readings. The smaller eigenvalue of G exceeds .499. This added component has root mean square √(βᵀGβ) ≈ .176401, giving a lower bound on the full-sector root mean square of P − D₀.

Putting b = β₁ + iβ₂, choose gain times z equal to b*/c*. The additive term is Σₖ wₖ D₀(k) − β·μ on all 22 inputs. Thus the protocol reads ⟨P₁⟩ exactly at its calibrated settings. This is a stationary estimate of the response to uniform exposure of the registered contacts. Other observation spaces can recover other components.

## A short calculation of the missing second moment

A two-sweep return in the trace must restore the initial charge layout. Every bond acts once per sweep. A transfer between unlike charges changes that prefix cut by ±1, ±3 or ±4. Each signed change fixes the ordered pair uniquely. Hence the same bond must transfer in the second sweep with the reverse pair. **Adjacent bonds cannot both transfer.** Between visits to the first bond its shared seat meets the neighbouring bond exactly once. A transfer there changes its charge, preventing the required reverse pair. Equal-charge rotations leave the charge unchanged.

Consequently only matchings of the eleven bonds need be considered. Choose a subset of disjoint unlike pairs and swap precisely those in both sweeps. Keep the amplitude for every other unlike pair to stay and the full equal-charge rotations. At a visit multiply by the electric phase for that layout. Relative to it, for a proposed change Δ in squared cut, put g = π/4, h = Δ/216 and r = √(g²+h²). The two amplitudes have common factor exp(−i(g+h)). The stay factor is cos r + i h sin(r)/r and the transfer factor is i g sin(r)/r.

For each resulting path take the normalized traces of the ordered colour and neutral rotations. Sum amplitudes over the 938,596 compatible layout and matching choices and divide by 13,860 layouts. One independently propagated layout checks all thirty internal diagonal returns against the matching expansion in aggregate. This reduction uses the repeated schedule and open path, with no observation inserted between sweeps.

## Resolution and rival preparations

Relative to 10.565305723, the original sector mean, the projected shifts are

| Preparation | Least shift | Greatest shift |
|---|---:|---:|
| Compact, arbitrary coherence | −.0389092 | −.0136029 |
| Central splits, sharp or classically mixed | −.0060973 | −.0060612 |
| Central splits, arbitrary coherence | −.0346946 | +.0317845 |

The normalized sum of the first two split columns shifts by −.0203091. Their equal classical mixture shifts by −.0060792. For matched minority amplitudes N minus P ranges from −.004632 to +.016266. For example minority B gives a positive difference and minority C a negative one. The whole inventory and its localization enter the comparison. No charge or rest-energy ordering follows.

Assume absolute errors including numerical and calibration errors below 10⁻⁷ per component of t and μ(k), 10⁻⁶ per component of c, and 10⁻⁷ per original return probability. The resulting error in G is below 10⁻⁷ since ‖μ(k)‖ < .018 and the t term costs half its complex error. With ‖β‖ < .25 the error in β is less than 3.2 × 10⁻⁶ by the inverse bound. The launch mean error is below 22 × 3 × 10⁻⁷ by the complex port errors. Combining these terms and rounding the coefficients and offset to 10⁻⁸ costs less than 5.2 × 10⁻⁶ per inferred price. The [integer check](test_local_mean.py) places the nominal compact shift below −.013602 and the sharp split shifts above −.006098. Subtracting both uncertainties leaves the stated gap. These are requirements on calibrated predictions. In a separate two-copy trial with ideal settings the signed average must additionally be estimated to the desired resolution. Errors of .001 per signed average would still preserve the separation.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_15
.venv/bin/python -B -W error -m "$p.local_mean"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_local_mean"
~~~
