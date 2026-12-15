# Which charged motion sets the frequency dependence?

**If the receiver follows only the lower, the real part of the apparent coupling can turn negative.** At a fixed bias and frequency, changing one other charge from its low line to its high line changes that estimate from −.007873 to +.026391. The lower gives the same position readings throughout this change. Including the other measured motion recovers 1/108 in all sixteen comparisons. A separate short measurement detects a delayed interaction that would fool both long measurements.

[Observer frequencies](bias_response.json) · [Replay](bias_response.py) · [Independent predictions and decoding](test_bias_response.py) · [Contact calibration](turn_scale.md) · [Activation above storage](../../research/native_pairs/README.md) · [Earlier order exchange](virtual_scale.md)

## 2a · Two real charge transfers around two active contacts

Use the ten holders below in order from zero on Level 1, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The wiring is deposited. Every measurement here is a simulated follow-up. Count continuing records including waits. The parties align their starts and use fresh copies for incompatible readings.

    holder       14  32  35  34  73  53  55  54  57  77
    f =  0        1   2   3   ·   5   ·   ·   ·   ·   ·
    f = −1        1   2   ·   ·   5   ·   3   ·   ·   ·

The numerals in the last two rows are labels. Colours 1,2,3 each carry +1 in thirds. The lower 5 carries −3. Each rightward field is the sum of the charges to its left, including that link's left endpoint. The exterior vanishes. Keep every electric write. Only the lower and colour 3 turn, each with the vacancy on its immediate right. Call their rightward occupancy probabilities X and Y. Supply the low stationary line for the lower. Compare the low and high lines of colour 3. Put no labels on either moving charge during the trial.

* **Source.** Book a whole exchange of seats 0 and 9, making adjacent exchanges on links 0 through 8 then 7 down to 0. Release both active contacts for one count. Undo the booking. This sends colour 1 across every cut and back. It reduces the field on each active link by one for the pulse. Use the same delay convention for both preparations.
* **Free motion.** Wait n further counts with both contacts active. Ask for the two rightward reports on separate copies. Other copies go to the receiver with no intervening measurement.
* **Receiver.** Interfere a bypass with an exchange of seats 1 and 8 by the same routing rule, a wait of m counts and the inverse route. During the wait only the spare pair of blanks at 6,7 or 2,3 meets on both paths. Read two bright probabilities (1+Re Zₘ)/2 and (1+Im Zₘ)/2 with matched bypass phases. Every write and position on either sharp alternative is restored before combining paths. Include every attempt.

The command slots, coherent control, reference phases and selected matching are apparatus. Assign no elapsed range to a routing permutation. The work comparison concerns the change of live electric price while colour 2 is across the guide. It excludes delivery, switching supplies and preparation. One angular price unit corresponds to six [v4 work units](../../dynamics.py).

## Set a temporal scale before the receiver looks

Keep the final appointment at N=32768 live counts. Choose the age n=0,…,N−1 of the pulse at that appointment. The other N−1−n counts precede the pulse and preserve the stationary preparation. At each k=8192,8193,8196,8204 set ω=2πk/N on these matched counts. Use four random schedules with probabilities (1±cos ωn)/N and (1±sin ωn)/N. The schedule can be checked directly from the source's booking log. For any reading, half the difference of the first two means minus i times half the difference of the last two gives its Fourier mean, denoted by a hat. No output chooses its own frequency. This tests the delay response to a single pulse. It needs neither coherent time bins nor a steady train of successive drives.

The receiver first calibrates on each sharp pair of occupancy bits (x,y) in order 00,01,10,11 with no source pulse. Write zₘ for the four complex readings. Set u=−arg z₁ on the short price branch. Put the four columns Re z₅₄, Im z₅₄, Re z₁₀₈, Im z₁₀₈ in M. Multiply the corresponding row of measured Fourier means by M⁻¹ to obtain a row a. Then

    inferred price response    Ŵ = a u
    held short comparison      Ẑ₁ = a z₁
    inferred coefficient       K = Ŵ/(−6 X̂ + 2 Ŷ).

This decoding uses the sharp calibrations and separately measured X,Y. It does not propagate either moving charge or prescribe a value of K. It assumes that the four sharp price alternatives suffice for the receiver. The held short comparison tests that assumption.

## Why a sign reversal is possible

For fixed positions the receiver changes seven fields by −1. With χ the coefficient of the electric squares the price is therefore

    u(x,y) = χ (b − 6x + 2y),     b = −9 at f=0 or −1 at f=−1.

Indeed moving either charge q right reduces just its original field by q, changing the price difference by 2qχ. The neutral waiting contact fixes both blanks. The receiver operator is diagonal with entries exp(−im u). Consequently a is exactly the Fourier mean of the four occupation probabilities, even for coherent joint inputs. At any nonzero bin the constant drops out. This proves K=χ whenever the denominator is nonzero for this sector and detector. Resolving only one motion instead gives χ[1−Ŷ/(3 X̂)].

| Lower bias | k | Real part using X alone, colour low | Colour high | Magnitude of the omitted price response |
|---:|---:|---:|---:|---:|
| 0 | 8196 | −.007873 | .026391 | .00005455 |
| 0 | 8204 | .009317 | .009202 | .00000286 |
| −1 | 8192 | .013964 | .004555 | .00007463 |
| −1 | 8193 | .009088 | .009430 | .00001239 |

The omitted term is measurable as half the difference of the two receiver readings. The disjoint turns factor, and the two orthogonal colour preparations average to the identity divided by two. Unitary evolution keeps this mixture fixed through the pulse. Thus switching lines reverses Ŷ with X̂ unchanged. The equal mixture removes the colour contribution at every nonzero Fourier bin. Its mean occupation remains 1/2. The intrinsic coefficient test keeps both motions. On both arms at all four frequencies and both biases, |K−1/108| is below 10⁻¹⁰ using the rounded receipt.

## Does the resting price locate a change?

For charge q with home field F the one-contact price increment is d=[(F−q)²−F²]χ. The [native contact](../../research/native_pairs/CABLE.md) has diagonal g,g+d and off-diagonal −g after the common home price is removed. Thus

    Ω = √(4g²+d²),        m₀ = g + (d−Ω)/2.

The addition price m₀ compares with the specified store. The population oscillations use the gap Ω. With the [independently checked](turn_scale.md) nominal g=π/4 and χ=1/108, the lower gives

| F | m₀ | Ω | Nearest lower bin | Nearest colour bin |
|---:|---:|---:|---:|---:|
| 0 | .040562201 | 1.573005259 | 8204 | 8196 |
| −1 | .013766094 | 1.571041917 | 8193 | 8192 |

The first numerical column lies inside the [addition clock intervals](../../research/native_pairs/README.md) before rounding. The last column uses colour home F=3 or 0. The independent calculation applies the turn at F−1 to each input, then propagates the two line projections with relative phase exp(−inΩ). It predicts the raw probabilities including the held short readings without fitting the mixed response. Beyond the pulse either occupancy has only a constant and the two opposite gap phases. Finite windows spread each line over several bins. The omitted colour contribution even reverses at fixed lower activation and gap. Adding a common price per lower to every position including storage would change none of these comparisons.

## Predict a second scale from a different guide

Observer 1950's [charged pair clock](../row_02/charged_pair/gap.md) gives an independent comparison. Use Level 4, same release and seed, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. On its balanced holding matching the packed word lies Δ above the lowest separated charge and deficit. Each arm contributes half, [measured independently](../row_02/charged_pair/single_end.md). In the present notation the common detuning per arm is d/2. Its stabilization below the mean sharp price is Ω/2−g. Thus the Level 1 lower should oscillate at **Ω = 2g + Δ** if the same rotation and price difference apply. This transfers an angular difference per active count, with no shared elapsed clock assumed.

At each matched bias the measured Level 4 gap and exchange interval fix Ω. Average the two Level 1 colour preparations. One complex receiver price bin supplies two real end corrections, using k=8196 for f=0 or 8192 for f=−1. The other three bins test the predicted shape at that bias. In the equal mixture the real price sequence wₙ consists of a constant plus one oscillation. Its recurrence has constant right side. Sum it against exp(−inω)/N at a nonzero Fourier bin to get

    2(cos ω−cos Ω) ŵ(ω) =
        [(w₀−w_N) exp(iω) + w_{N−1}−w_{−1}]/N.

The two end corrections are real. Their values are fixed by one complex bin away from 0 and π. No pulse amplitude, launch phase or price coefficient is needed. The [measured gap intervals](../row_02/charged_pair/gap.json) give maximum held error below 4.1×10⁻¹⁰ on the rounded readings at g=π/4. Allowing the [independent exchange interval](turn_scale.md) gives below .0000013. For each setting the frequency factor (cos ω_input−cos Ω)/(cos ω−cos Ω) is monotone in cos Ω, has magnitude below 16 and stays away from a pole over those intervals. Recovering the two real coefficients and forming the corresponding held numerator costs at most twice the input error here. Add 297ε for input and held price errors with the budget below.

A different charge-pair experiment adding .0002 per active equal pair shifts the reported gap while keeping the isolated mixed-contact calibration. Substituting that gap at f=−1 misses bin 8193 by over .0004 at nominal g. This control changes the reference used to predict the frequency. It does not change a single contact on the receiving guide. The measured gap locates an offset from the neutral oscillation frequency. Neither this success nor the storage price identifies the lightest charged excitation of v4 or an onset of running.

## A delayed interaction that evades the long readings

As a separate control change the receiver price by λ times the difference of two flags. One records a source pulse just completed, the other a pulse completed 2048 counts earlier. Latch the difference at the receiver appointment throughout its dwell and add that price only to the transferred arm. This is a changed interaction with explicitly supplied memory. It conserves norm. There is no flag during sharp calibration. The moving charges and all their readings are unchanged.

Its added Fourier price is λ[1−exp(−2048iω)]/N. Choose λ=2π/54. Either long dwell then accumulates a whole number of turns. Every reconstructed K still passes. But the held short reading differs from its forecast by more than .0000045 at k=8196 and 8204 on both arms at both biases. The unaltered trials miss by less than 10⁻¹¹. The test can therefore expose a delayed contribution after accounting for both charge motions. An uncalibrated reference carrying the same memory could imitate it.

**Resolution.** Suppose each raw rate including preparation, scheduling and rounding is accurate to ε≤10⁻⁸. The largest absolute row sum of M⁻¹ is below 2.04. A calibration error contributes at most 8ε per row of M. The Fourier row of long quadratures costs less than 12ε in sum norm. Since the true occupation row has sum norm at most one, the error in a is at most 42ε by the perturbed inverse bound. Each sharp angle costs at most 3ε and |u|<.14. Thus Ŵ costs at most 9ε and the short comparison including its direct reading below 52ε. All measured denominators exceed .00125 in magnitude. The error on K is below 7600ε, sufficient to distinguish the sign changes above. These are instrument requirements. The nominal propagation check uses the registered constants. A prediction over 32768 visits at finite angular calibration error requires a separate accumulated phase budget.

**Scope.** This excludes attributing the observed sign change to a varying electric coefficient on these prepared contacts. It establishes a frequency-dependent mediated effect with a controllable sign. It leaves open a coupling that changes across scales after the measured motion is removed, and a predicted onset from an independently identified lightest charged excitation. No physical momentum conversion or absolute rest mass follows.

In the [receipt](bias_response.json) divide rates by 10¹². For each bias the arms are low then high. Each native entry indexes bin, schedule (+cos, −cos, +sin, −sin), then three real and three imaginary bright rates at m=1,54,108 followed by the lower and colour tip rates. The control entries store only the two altered short rates.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_23
.venv/bin/python -B -W error -m "$p.bias_response"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_bias_response"
~~~
