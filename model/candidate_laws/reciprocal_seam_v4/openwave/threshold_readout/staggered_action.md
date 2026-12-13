# A positive oscillator action on the eight staggered electric cuts

**The registered turns determine a conservative quadratic action that predicts all eight weak responses.** Use each pair's actual appointment in the contact order. A pulse train chosen to cancel a separately measured charge beat gives a large surviving signal twelve sweeps later. The effective interaction also fails a stronger test. No single undamped frequency, even one freely chosen for each preparation, explains its delayed part across these cuts.

[Held readings](staggered_action.json) · [Calculation](staggered_action.py) · [Checks](test_staggered_action.py) · [Eight-cut inverse](inverse_field.md) · [Direct-action exclusion](causal_action.md)

## What the holders compare

Use the [stationary preparations](../row_15/nine_meter.md) on holders 1557806147 through 1557806862. Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`, supplies contacts and priorities. These are simulated trials under Reciprocal Seam v4. Supply the lowest stationary duration line of N or P, fixed exterior, parked faces, the ninth exchange held and all electric waits. The first nine sites carry total charge zero or +1 e. The held tenth carries the compensating inventory.

At cut i the two neighbours apply exp(iJFᵢ) or read their mean flux Fᵢ in thirds on fresh copies. A sweep takes four matched continuing records, including waits. The [visit alignment](reciprocal_clock.md) gives one appointment per sweep on each cut. At sweep k their native stops are

    (3,2,5,4,7,6,9,6) + 4k.

Write hᵢ = 1 for even i and 0 for odd i. The aligned index at that appointment is t = 2k+hᵢ. Each index carries four possible pulses and four possible terminal readings. A missing pulse means zero input. No measurement is available on the other four cuts at that index. This is an ordering of comparisons, with no assumption of equal elapsed time between indices.

## Derive the action from the source

Let U be the four registered turns in order, with multipliers exp(−iqₘ). Denote the selected line by 0. Pull each Fᵢ back through its own first appointment to obtain Bᵢ. Write

    cᵢₘ = ⟨0|Bᵢ|m⟩,      Ωₘ = [(qₘ−q₀) mod 2π]/2,
    aᵢₘ = exp(iΩₘhᵢ) cᵢₘ.

The launch term m = 0 contributes zero. For allowed positive index lag L, differentiating the source pulse gives the [ordered response](beat_pole.md#separate-propagation-from-the-inverse-equation)

    Rᵢⱼ(L) = −2 Im Σₘ exp(−iΩₘ L) aᵢₘ conjugate(aⱼₘ).

Indeed L = 2(k−n)+hᵢ−hⱼ for receiving sweep k and sending sweep n. The two appointment factors remove hᵢ−hⱼ from the exponential. At L = 1, and whenever the two appointments are too close for the chain of visits, the response is zero.

[Reciprocity](reciprocal_clock.md#why-the-amplitude-is-reciprocal) gives equal responses on exchanging i,j at fixed L. The difference is proportional to the sum of cos(Ωₘ L) Im[aᵢₘ conjugate(aⱼₘ)]. On the allowed parity of L these cosines resolve into exponentials with ratios exp(±2iΩₘ). All the ratios are distinct on the calibrated sectors below. Hence the Vandermonde identity forces each imaginary part to vanish. Rephase each column to be real. Define

    Hᵢₘ = √(2 sin Ωₘ) aᵢₘ,        A = diag(2 cos Ωₘ).
    Lₜ = ½ xₜᵀ A xₜ − xₜᵀ xₜ₊₁ + Jₜᵀ H xₜ.

Stationary variation gives xₜ₊₁ = A xₜ − xₜ₋₁ + Hᵀ Jₜ. Start at rest. Read the appointed components of H xₜ. An impulse gives H diag(sin(LΩₘ)/sin Ωₘ) Hᵀ by the sine recurrence, exactly the required slopes. This proves the response for any finite weak pulse train to first order. Between drives

    ‖xₜ₊₁‖² + ‖xₜ‖² − xₜ₊₁ᵀ A xₜ

is conserved by substitution and positive definite since |cos Ωₘ| < 1. It is a quadratic invariant of the response equation. No identification with a measured rest energy enters.

**Local source and readout.** The rows of H are independent. The two parity blocks are orthogonal by the zero response at lag one. Within each block H A Hᵀ is the positive diagonal of first returns at lag two. Thus one can take the first eight coordinates to be y = H x by writing x = Hᵀ(HHᵀ)⁻¹y + Zb with Z an orthonormal basis for the kernel of H. The local term is Jᵢ yᵢ and the same yᵢ is read. The kinetic matrix stays positive under this invertible change of coordinates. Its entries and the remaining couplings can be dense. Causal propagation of the measured signals follows from the ordered turns. No nearest-neighbour law for the hidden coordinates follows.

**Why the clock matters.** On just one parity, lag 2k gives the sine of 2kΩ. The fast oscillators with Ω above π/2 then have negative first weight. This agrees with the [exclusion of positive discrete weights](positive_action.md) for one update per sweep. This construction updates twice per sweep in the aligned order, using only the prescribed appointments. The lift to 0 < Ω < π selects a positive representation. Integer sweep observations allow aliases, and do not fix a unique interpolation in seconds.

## Cancel the measured beat, predict the residual

Use the [independent charge reading](../row_15/nine_internal.md) of holder 1557806464 and the [visible flux ports](beat_pole.md). Apply three pulses one sweep apart to the same cut with weights (1, −2 cos Δ, 1), rounding the middle weight to billionths. Use opposite signs on independent copies with overall scale 10⁻⁵. At each cut's appointment k = 12 report the mean difference divided by 2 × 10⁻⁵. No intermediate readings or fitted driven rates enter the prediction.

| Launch | Pulsed pair | Δ, radians per sweep | Predicted at same pair | Measured | Measured at opposite-parity cut |
|---|---|---:|---:|---:|---:|
| N | 1557804672 and 1557804864, cut 2 | −.227230 | −1.648551 | −1.648551 | −.948115 at 3 |
| P | 1557806144 and 1557804672, cut 1 | +.902537 | +1.409975 | +1.409975 | +.376404 at 2 |

Every one of the sixteen predicted slopes agrees within 10⁻⁷ in numerical replay. The impulse calculation also checks [all individual responses](nine_scale.json) at aligned lags 2 through 11.

The pulse polynomial vanishes at both exp(±iΔ). With beat-angle error .00023 its modulus there is at most 2 × .00023 plus rounding. A centred flux has norm at most 4.5 on the held sector. Thus even a pure response of amplitude 2 × 4.5² at that frequency would leave less than .01864. The total absolute pulse weight is below four. Repeated commutation gives central-difference error at most 4.5 × 36³ × 10⁻¹⁰ / 6 < .000004. Mean error η adds at most 10⁵η. Even η = 10⁻⁷ resolves the surviving same-pair signals. The angles, weights, predictions and invariant in the receipt use billionths. Flux means use trillionths.

## Does one frequency explain the interaction after propagation is removed?

Take the [inverse response coefficients](causal_action.md#why-a-direct-action-on-the-measured-fluxes-fails) Vₙ. For neighbouring cuts i,j inspect V₅, V₇, V₉ on this pair. Their lags in the equation for the drive are 3, 5 and 7 index units, one sweep apart. Allow arbitrary prompt terms through lag one. If the later three coefficients come from one undamped frequency Δ with arbitrary amplitude and phase on each pair, the sine recurrence requires

    cos Δ = (V₅ + V₉)/(2V₇).

The [exact check](test_staggered_action.py) propagates .000025 error per allowed pulse slope through the inverse, verifies each denominator is nonzero and bounds all endpoint quotients.

| Launch | Pair of cuts | Required cosine | Second pair | Required cosine |
|---|---|---:|---|---:|
| N | 1–2 | −.447 to −.260 | 3–4 | .214 to .514 |
| P | 1–2 | −.981 to −.617 | 0–1 | −.339 to −.062 |

Both independent charge beats have cosine above .61, including their calibration errors and all whole-turn aliases. Even choosing another common frequency fails on each preparation. The pairs were selected after inspecting the inverse. This test concerns the specified calibrated ports. Additional delays, other frequencies, damping or instrument memory can change the conclusion. The effective interaction varies with the temporal comparison on a held guide. Neither experiment identifies the lightest charged excitation or predicts an intrinsic onset of running from it.

## How many real oscillator coordinates are needed?

**Finite records alone require at least 12** for a linear second-order realization with instantaneous input and readout and no further memory. Put four possible pulses at each of indices 0 through −5 into separate columns. Put the four outputs at each of indices 1 through 6 in rows. A common shift by an even number puts all appointments after preparation. The resulting 24 by 24 matrix T uses measured lags through 11. Integer elimination on TᵀT bounds its least singular value above .006 on N and .002 on P. Entry errors .000025 cost at most .0006 in operator norm. Thus the intervening response must carry 24 real degrees of freedom, at most two per oscillator.

**For the entire calibrated source sequence the minimum is 1,259** in the fixed linear oscillator class above. Each nontrivial multiplier relative to the launch and its conjugate is distinct, and each mode has a nonzero entry on some cut. In the same-cut impulse sequence at lags 2k this gives a nonzero pair of poles. Taking all cuts gives 2 × 1,259 distinct poles. Sampling a d-coordinate second-order system once per sweep factors every sequence through powers of one 2d-dimensional transfer matrix. It has at most 2d distinct poles. The displayed action attains the bound. This argument allows the same periodic switching of appointments throughout and excludes extra stored delays.

The latter count assumes the [source spectral calibration](../row_15/nine_internal.md#calibration-and-a-common-change-of-clock). For each computed unit column the residual including the 1.1 × 10⁻¹⁰ operator allowance is below 10⁻⁹. Nearest sweep chords exceed .00002. The disjoint residual disks each contain one exact eigenvalue by normality and dimension. Among the 1,259 relative multipliers, their conjugates and 1, the minimum computed chord exceeds 3.6 × 10⁻⁷, losing at most 4 × 10⁻⁹ from both endpoints. For a column the distance up to phase from the exact line is at most √2 × 10⁻⁹/(.00002−10⁻⁹). Thus each centred flux element loses less than .0007 from both columns together, with a further .00001 allowance for evaluation and the appointment turns. The smallest computed maximum over the eight cuts exceeds .0023. These checks are conditional numerical bounds on the registered source. The finite terminal records do not by themselves resolve 1,259 lines.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -W error -m "$p.staggered_action"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_staggered_action"
~~~
