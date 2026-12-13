# One receiver can recover both the launch and the stopping count

**At eight calibrated stops one fixed terminal comparison can return the six launch amplitudes and identify the stop, with 8.5% success per original attempt.** This works for the uninterrupted release and for the surviving copies of a specific split monitor, counting every stopped attempt as a miss. The receiver gets no clock label. It needs a much wider coherent comparison than the [24-pattern detector](../row_15/phase_filter.md). On two stops outside its calibration the success flag occurs on fewer than .6% of attempts and any age it gives there is wrong.

[Simulated records](common.json) · [Calculation](common.py) · [Independent bounds](test_common.py) · [Earlier support test](intact.md) · [Charge and colour settings](octet.md)

## The observed comparison

Use the [signed ten on twelve holders](escape.md#one-launch-and-one-release) from 1557806156 to 1557806862. The release `20261203-electric-seams-v1`, Level 202 radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac` supplies the path and priorities. All new records are simulated follow-ups. The companion moves, both end vacancies are active, the exterior stays fixed and faces are parked. Count continuing records including waits. Choose one of 48, 52, 56, 60, 64, 68, 72 and 76. Compare fresh copies and withhold the stop and initial class from the terminal receiver.

Keep the six positive reports within nine consecutive holders, with the third and fourth adjacent. Require the [octet comparison](octet.md#where-the-three-bits-come-from) between the first and last three. Within the signed colour space this discards the product of two determinants. Keep a coherent yes/no answer to the joint condition. Reading the precise matching positions or colours into a separate log would change this detector. There are 14,490 retained position patterns with four orthogonal colour directions each. This aperture does not assign the other four stocks to a particular body.

A successful receiver writes one of eight counts and returns a six-dimensional register. Read N versus P and the minority position there. On separate trials choose superpositions of the six launches and check the same relative signs in the returned register. On failure write a miss. Returning an arbitrary quantum input means preserving it for that choice of measurement. It does not mean inferring all six amplitudes from one trial.

## What the calibration must supply

For a fixed count t, let Fₜ map the six inputs to those retained outputs. Let Gₜ do the same after requiring negative answers on the [two-adjacent-vacancy monitor](intact.md) at every count, with no normalization for survival. Set Dₜ = Fₜ − Gₜ. This is the **coherent sum** of contributions that pass through a first such split at any count. Use the same writes and relative phase reference for Fₜ and Gₜ.

The [record](common.json) contains the complex comparison matrix H = X†X in trillionths, where

    X = [F₄₈ … F₇₆   D₄₈ … D₇₆].

To determine the entries, measure the two pass rates for each pair of retained columns u,v of F and G and the interference between the alternatives. A controlled launch into two arms with equal amplitude, a common terminal pass register and a plus output at phase z gives rate ‖u + z v‖²/4. Subtract opposite settings to recover Re⟨u,v⟩ for z = 1 and −Im⟨u,v⟩ for z = i. Form differences for D only after this step. The calibration needs coherent control of the two schedules, a memory for the earlier output and no distinguishing record on the accepted comparisons. A monitored negative branch has its flags in the same blank condition as the free branch. In the experiment itself the receiver acts on just the terminal output. The detector needs calibrated access to the actual columns, or their coherent inverse, for its implementation. A table of overlaps alone specifies its existence on that span. No such apparatus is inferred in the archive.

The [independent check](test_common.py) recovers all 576 earlier compact octet probabilities from this one matrix, including both schedules, six sharp inputs and the thirty sign and quarter-turn comparisons at each age.

## A finite recovery bound

Take Y = [I₄₈ 0]. For any coefficients a the desired successful operation R must send Xa to √p Ya. A contraction can do this exactly when

    H − p Y†Y ≥ 0.

Necessity follows by comparing norms. Sufficiency follows by defining the map on the span, where the inequality also guarantees consistency on a null vector. Set the map to zero on the orthogonal complement. A failure output with amplitude operator √(I−R†R) completes the instrument. On this full-rank bank R = √p Y H⁻¹ X†. For each t, RFₜ and RGₜ therefore return the same six inputs with amplitude √p in the slot for t. RDₜ vanishes. One common phase per slot has no effect on this tagged measurement.

For the rounded records the largest p lies between **.08546 and .08547816**. The calculation uses .085. If all eight slots are required to return the same coherent output with the same phase, take Y = [I₆ … I₆ 0 … 0] instead. Then the optimum is between .01447 and .01447430. These optima refer to the specified linear maps, including rejection of all eight D blocks.

The lower tests subtract the proposed p Y†Y and an integer-scaled square from H. Exact integer products check strict diagonal dominance of the Hermitian remainder with margin above 10⁻⁵. A single integer complex vector gives a negative quadratic form at each upper value. The lower bounds survive a perturbation of H below 10⁻⁵ in operator norm, for example less than 7 × 10⁻⁸ per real and imaginary entry after forming the differences. For example, error ε per controlled plus frequency costs at most 2ε per real or imaginary component of a raw overlap. A D index doubles that bound. With 48 weights of one and 48 of two, the operator error is at most 2√2 ε (48 + 4 × 48) plus 48√2 × 10⁻¹² for final rounding. Thus ε = 10⁻⁸ suffices for the lower certificates. This certifies existence for recalibrated columns. If each physical map Fₜ and Gₜ changes by at most δ in operator norm, a fixed ideal contraction can err by δ in amplitude on a unit input, hence at most 2δ+δ² in probability on that branch. The reported decimal controls are numerical. The experiment assumes an ideal preparation and coherent receiver, without an attained counting precision.

## How well must one contact be calibrated?

The direct overlap method needs no model of the contact errors. To transfer a calibration between nearby launches on the registered model, assume the only uncertain parameters are the common exchange g and electric coefficient χ. Keep the preparations, relative phases, monitor, cut convention and all other apparatus fixed. Use absolute errors at most 10⁻⁹ on both the raw [single-contact rates](../row_15/calibrated.md) and the controlled comparison rates above. This is a sufficient budget, with no claim to have reached it.

* The conditional calibration error is at most (1+.548) × 10⁻⁹/(1/3−10⁻⁹) < 5 × 10⁻⁹. The [interval check](test_common.py) gives |δg| < 6.4 × 10⁻⁹ and |δχ| < 1.49 × 10⁻⁹ on the chosen branch.
* Each count uses at most four exchanges and squared cut sum at most 244. The norm change on Fₜ or Gₜ is bounded by 76(244|δχ|+8|δg|) by telescoping the unitary visits and contractions. Each Dₜ can change twice as much. Stacking the sixteen maps costs a factor √(8+4 × 8), so ‖δX‖ < .0002.
* After the controlled rate and rounding errors the margin η in ‖Xa‖² ≥ p₀ ‖Ya‖² + η ‖a‖² is above 9.32 × 10⁻⁶. Cauchy–Schwarz gives √p ‖Ya‖ + ‖δX‖ ‖a‖ ≤ ‖Xa‖ whenever p/p₀ + ‖δX‖²/η ≤ 1. The test checks this for (.085, .08546) and (.014, .01447). Both operations therefore still exist with recalibration. This argument gives no comparable guarantee for the last digits of either optimum.

## What this rules out and what survives

* **The narrow receiver was limiting.** Its limit of three consecutive stops follows from projecting onto one colour direction on 24 patterns. A wider detector on the very same release can recover the launch without being told which of eight times occurred.
* **It does not establish uninterrupted binding.** Cancellation of Dₜ uses all split times with their registered amplitudes. On independent copies of the free branch change only the sign on the specified gap at count 20. With the same .085 receiver the probability of a wrong count now exceeds one per million original attempts for every launch and calibrated age. This control changes all terms present on that gap at 20, regardless of first arrival. Separate fragments, different gaps and irreversible time marks are outside the inference.
* **The count label only works within its calibration.** At 44 and 80 the same receiver has total pass probability below .006 on either schedule. These comparison columns and the count-20 sign change enter only after calibration. In a separate mode, before reading or logging the count, one can apply the contraction [Q₁ … Q₈]/√8 for any six-dimensional unitaries Qⱼ. Erase external copies of the slot and use an independently phase-matched reference to see a phase. This gives any selected phase or relabelling at the eight ages with probability .085/8 per original attempt, with the same cancellation. A rest phase therefore needs a reference fixed independently of those returns.
* **A simpler observation can recover a mean distinction.** On fresh trials the [charge and colour score](../row_14/compact_readout.md) can discard resolved positions after reading them. It has no claim to preserve arbitrary coherent inputs.
* **The scope is the complete signed ten.** This is a finite test of recoverable information shared by the holders. The price of separating a particular nine from its companion and the energy carried by either remain unresolved.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$m.common" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_common"
~~~

Omit `--mounted` to replay the deposited chart.
