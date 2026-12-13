# What does the conserved duration response predict?

**A holder can weigh a release by comparing the two visits at a randomly chosen age. Using that conserved reading alone to run the clock gives the wrong return on every one of twelve panels.** Two separate contact calibrations supply the missing phase. Together they predict both the lower's return at count 2 and the full arrangement at count 18. All twelve comparisons use the [registered law](../../SPEC.md).

**[Four visits on the signed ten](../row_15/residual.md)** give a conserved component which cannot commute with the sharp positive-charge question at either end. [One sweep against a reference](../row_15/stationary.md) prepares two stationary groups that differ by over .27714 radians per sweep at the same mean neutral exchange sign. That calculation uses a sum per four-count sweep, while the two-contact calculation below uses a mean per count.

[Detector and calculation](lapse.py) · [Counts and bounds](lapse.json) · [Independent checks](test_lapse.py) · [Catalogue lookup](../rest_reference/energy_index.md) · [Three visits](orbit_phase.md)

## Which clocks and which records?

For each isolated trial the holders count matched continuing records from release, including waits. A sweep consists of two visits A then B. On independent copies they compare the electric readings and the odd sign under the full reciprocal exchange on an active link. The latter requires coherent access to the alternatives including their electric writes. An intervening measurement would change later probabilities. End each trial at the selected visit.

The [Level 202 guide](../slice202/long_13952.md) and [entry index](../rest_reference/energy_index.md) identify 164,592 releases in six groups, each with two choices of the gate field. One group member has holders A,H,B numbered 1442341204, 1442341236 and 1442341207. Observer 0 received their initial reports at counts 6785, 6784 and 6786 on its own clock. The experiments below are fresh simulations. The archive supplies no subsequent motion for those reports. Isolation, field settings, preparation of coherent inputs, calibrated contacts and matched waits are supplied.

## The finite action and a conserved part of its derivative

Start from the [material action](../../research/observer_clock/ACTION.md). Take phase in radians. In the chart of arrangements and their matched link readings the registered generators have the form

    hⱼ = diag(Σ_enrolled E²/108) + g Σ_active (I − Sₑ),    g = π/4.
    Lⱼ = i(ψ†ψ̇ − ψ̇†ψ)/2 − d ψ†hⱼψ.

The electric sum includes waiting links. The exchange term is twice g times the odd projector. The amplitudes encode predictions for the compared records. Varying ψ† gives the ordered visit evolution. Multiply both durations by d at fixed order for the derivative only. The registered value is d = 1. Write A = exp(−ih₀), B = exp(−ih₁), U = BA. Then

    D = i U† ∂d U / 2 = (h₀ + A† h₁ A)/2,
    P = Σλ Πλ D Πλ,     U = Σλ λ Πλ.

D is the mean of the two readings on the launch. P keeps full equal-phase blocks. It is the **unique conserved Hermitian observable with the same means as D on every stationary preparation**. Commutation excludes entries between different phases. Agreement for every ray inside each phase block fixes the entire block by polarization. This also proves positivity. Averaging TʲD with T(X) = U† X U over successive sweeps converges to P, by the geometric sum of each nonconstant phase. Independent synchronized guides with additive readings give the sum of their P's even at accidental joint degeneracies. Starting at the second contact carries P by A. The old and new first two readings can differ by a time difference whose mean vanishes on stationary inputs.

### A finite stopping rule and an all-time bound

For each nonzero principal phase difference ω occurring in D choose m = ceil(π/(2|ω|)). The factor 1 − 2 cos(mω) tᵐ + t²ᵐ has nonnegative coefficients and vanishes at exp(iω). Multiply these factors and divide by the value at one. Thus a probability distribution w on finitely many delays gives P = w(T)D. The receipt uses shorter products verified for these guides, with m = 1 throughout and one or two extra factors 1 + t before normalization.

    Z = Σⱼ (Σ_{k>j} wₖ) TʲD     where the inner sum runs over k > j,
    D − P = Z − T(Z),
    ‖Σⱼ₌₀…ₙ₋₁ TʲD − nP‖ ≤ 2 ‖Z‖.

The equality follows by subtraction of adjacent tails. This bounds the accumulated signed deviation of the **mean duration response** for every number of complete sweeps. A sum of both visit readings rather than their mean doubles the bound. There is no bound here on absolute work at switches, on a changing schedule or on the size dependence of Z. The argument works on any finite repeating guide with D defined by its mean over a cycle.

## Two checks on the Level 1 wiring

Use [0–16–12](STEADY.md), first 16–12 then 0–16 with the compensators and fields of [the contact meter](METER.md). These are the P readings for a sharp marker at each holder in turn.

| Marker and background | 0 | 16 | 12 |
|---|---:|---:|---:|
| Colour among two other identical colours | .495095 | .719495 | .495095 |
| Colour among vacancies | .449168 | .682484 | .466923 |
| Lower among vacancies | .452098 | .758499 | .610200 |

The first row is 5/108 + (π/2)(2,3,2)/7 by the [three-repeat identity](duration_source.md), with a balancing lower at 3. The new reader therefore realizes the [middle price ordering](../onset/choice.md) without fitting a conserved price to the persistence outcome. The registered angle still enters the experiment. Fair independent transfers match the first sharp move and forget the launch on repetition. This supports the scoped row 04 comparison. It does not derive the choice of preparation or force the angle.

On [24–2–5–21](../calibration/LOCALITY.md), release two lowers among two colours. Visit the middle then both ends. Compare the normalized sum and difference of placements 02 and 13, numbering from zero and including the corresponding fields. The initial D is identical. P gives **.992278 and 1.166541**. Every instantaneous operator that leaves at least one of these four different matter labels untouched has zero cross term between the placements. No sum of such terms reproduces P on this sector. Local comparisons at later ages do recover the difference. A conserved integrated reading does not by itself identify a local stress.

## A detector independent of the sweep frequencies

For the twelve panels delay by a sum of ten independent uniform draws from 0 through 7 sweeps. At the chosen age select one of the two visits fairly. Each has one active link. Set s to the largest electric price plus 2g. With probability 2g/s ask for the odd sign. Otherwise measure the electric price and accept with probability equal to its fraction of the largest price. The yes rate times s is the delayed mean. The simulation draws the binomial total from that marginal probability. It uses 2⁴⁰ virtual shots per setting to study resolution.

Use six sharp arrangements of lower, upper and vacancy. For each i < j add their normalized sum and the sum with i times the second amplitude, giving 36 settings. Subtract the two diagonal means' midpoint from the real setting and subtract the imaginary setting from the midpoint to recover the complex off-diagonal entry of the estimate M.

* The upper and vacancy have the same charge. Interchanging them commutes with each visit. Only differences within either three-dimensional parity sector can leak. On the [prior calibrated lines](../rest_reference/README.md), the modulus of the eight-stop average is below .17 for every such difference, including the allowance of 10⁻¹⁰ per angle. Ten draws raise this to the tenth power. Line data certify the error after the fact. They do not set the blind delays.
* At 99% simultaneous coverage under independent binomial sampling, each of 432 frequencies has error ε ≤ 2.274 × 10⁻⁶ by Hoeffding with rounding allowance. A row sum gives ‖M − P‖ ≤ δ = s[(1 + 10√2)ε + 5(.17¹⁰ + 10⁻¹⁰)] < .000061. This assumes the stated coherent and electric calibration. It excludes additional systematic errors.
* The launch excess 2(⟨P⟩ − min P) is within 4δ of the estimate in radians per two counts. On panel 00 the interval is [1.585235, 1.585715] versus [1.59110, 1.59117] for the [minimum over generators of the same sweep](../row_02/launch_floor.md). The duration excess is below this minimum on ten panels. On panels 06 and 07 it is above the minimum, so those two comparisons alone do not exclude all generators. The two separate 99% sampling budgets give at least 98% joint coverage.

### Why P cannot run the clock

For any Hermitian K generating U up to phase, match the six eigenvalues of 2M to the six calibrated angles in every possible order. Reduce each set of residuals modulo 2π. The smallest arc containing the residuals has length 2π minus the largest circular gap. Half that length minimizes the largest circular error over a common zero. Minimizing over all 720 assignments also allows every choice of whole turns. By the Hermitian eigenvalue perturbation bound, subtracting 2δ and angle uncertainty leaves a lower bound on ‖2P − K‖. It exceeds **.12857 radians per sweep on all twelve panels**. On panel 00 running exp(−2iM) predicts .310852 for finding the lower home after one sweep. The separate home bank gives .250302.

### Recover the missing phase from individual visits

P has simple spectrum within each parity on the tested panels. Hence each of its six resolved rays v is a sweep eigenvector. Evaluate the two characteristic moments a = ⟨v|A|v⟩ and b = ⟨v|B|v⟩ separately on the **same** ray using the calibrated spectral weights of each hⱼ at launch. From Av = λB†v one obtains

    a = λ conjugate(b),     λ = ab / |ab|,     θ = −arg λ,
    Γ = θ − 2⟨P⟩ᵥ  mod 2π,     K = Σᵥ θᵥ |v⟩⟨v|.

The common nonzero overlap is essential. With time in sweeps the finite effective action has L = i(ψ†ψ̇ − ψ̇†ψ)/2 − ψ†Kψ. This gives the registered comparisons at sweep boundaries. Γ is the phase omitted by using the duration reading alone. Neither its branch nor a common energy zero follows from return probabilities. The calculation uses the source generators, which could also be multiplied directly. Its test is the decomposition of the measured response and the prediction of different terminal observables. The [three-visit comparison](orbit_phase.md) needs a further cyclic measurement. A [single marker on a tree](../row_02/anchor_clock.md) admits a simpler endpoint reader.

The least estimated within-block spacing r exceeds .47 and both moment moduli exceed .75. Projecting the residual of an estimated eigenvector onto the other exact lines bounds its projector error by η = δ/(r − δ). Each expectation error is at most 2η. With c the least estimated modulus, the phase error is at most β = 2 asin(2η/c). The probability error after n sweeps is at most 2(3η + nβ) plus rounding, summing within a parity and taking the larger block. These bounds assume exact visit calibration.

| Panel 00 comparison | Recovered | Separate simulated reading | Prediction allowance |
|---|---:|---:|---:|
| Lower home at count 2 | .25030234 | .25030197 | .001984 |
| Full arrangement at count 18 | .35586307 | .35586048 | .012088 |

Across all panels the two discrepancies stay below .000002 and .000005 respectively, with prediction allowances below .0021 and .0124 before the separate banks' errors. The ages also occur in the random-delay range. The terminal readouts and copies are independent of the duration detector. Adding the same scalar per visit shifts P by that scalar and changes neither return. No absolute rest energy or proper spacetime action is identified.

## Replay

Release `20261203-electric-seams-v1`. Level 1 seed 2026120113 manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. Level 202 radius 13,952 seed 2026120202 manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. Omit `--mounted` for the deposited inputs only.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.consensus
.venv/bin/python -B -W error -m "$p.lapse" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_lapse"
~~~
