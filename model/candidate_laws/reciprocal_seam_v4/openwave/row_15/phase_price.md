# Can a short phase measurement select the signed ten over a split?

**No phase filter using up to twenty free sweeps separates these preparations reliably in one attempt.** For any two preparations in the tested span, chosen with equal prior probabilities, the best such identification has success below 62.5%. Even a rare selected report leaves the probability of either preparation below 70.4%. This concerns phase alone. A detector that reads where the charges ended up has additional information.

[Port frequencies](phase_price.json) · [Calculation](phase_price.py) · [Integer certificates](test_phase_price.py) · [Free comparisons](free_beat.md)

## What the holders can compare

Use the [same twelve holders from 1557806156 to 1557806862](free_beat.md#one-guide-two-choices-of-preparation), the same four continuing counts per sweep U, and the same 22 launch columns V. These comprise six signed launches and sixteen separate preparations of the two minimum-price colour determinants with a central gap. Each includes its electric writes. These are simulated follow-ups on the Level 202 path and calendar identified by the manifest and the linked receipt digest. The nominal minimum price is the fourth matching's price at preparation. It need not persist under the free visits.

For calibration, compare a bypass holding column a to a second arm launched in column b and freely evolving for j sweeps. Report the plus port with the second arm multiplied by 1 or −i. Keep every terminal outcome. The two rates are

    P = (1 + Re Lⱼ[a,b])/2,      Q = (1 + Im Lⱼ[a,b])/2,
    Lⱼ = V† Uʲ V.

The receipt gives sweeps 1 to 20, both settings in order, reference row and incident column. Frequencies are in units of 10⁻⁷. The [checks](test_phase_price.py) also predict all 902 free return rates and the earlier relative fringes from these ports. A calibrated bypass and coherent recombination are supplied. An unknown phase common per sweep changes the origin of the phase ruler and preserves the bounds. Uncontrolled relative phases depending on the preparation or the delay can invalidate this calibration.

The instrument can respond. With matched reference and incident preparation the second setting at j = 1 gives .420253 for N_A and .512761 for the first split S. This is a phase measurement with acceptance amplitude (1−iz)/2 on a sweep multiplier z. Another control is a perfectly single frequency. It would give zero at one port of an appropriately phased one-sweep comparison with uniform mean 1/2. The measured lower bound below excludes that behaviour for every input in V.

## Which receivers are covered?

At sweep multiplier z on the unit circle let the probability of a given report be p(z), with 0 ≤ p ≤ 1 everywhere. Require a trigonometric polynomial of degree at most 20. This includes any bank of accepting amplitudes fₖ(z) mixing delays 0 through 20 with p = Σₖ |fₖ|². The same apparatus must be used on both inputs. It reads only phase, without a final test of location, colour or another internal label. For a launch Vx its pass probability is the spectral average of p under Vx. Write q for the average of p on the uniform circle.

One can always use a single polynomial f of degree at most 20 with p = |f|² on the circle. For a nonconstant p of actual degree d, multiply by zᵈ. The resulting polynomial has degree 2d and nonzero constant term. Its roots off the circle occur in reciprocal conjugate pairs by reality. Roots on the circle have even multiplicity by nonnegativity. Taking one member from each pair and half of each circle multiplicity gives f up to a constant, fixed in modulus at any positive point. The same argument applies to 1−p.

## A calibration independent of the chosen phase band

The 462 columns V, UV, …, U²⁰V have Gram blocks Gᵢⱼ = Lⱼ₋ᵢ with L₀ = I and L₋ⱼ = Lⱼ†. The integer calculation gives

    .616 I < G < 1.461 I.

For f with coefficients cⱼ, the probability is ‖Σⱼ cⱼ UʲVx‖². For unit x this lies between .616q and 1.461q since q = Σⱼ |cⱼ|². Apply the same argument to rejection with 1−q. Zero uniform mean means the event is impossible on both preparations. Otherwise no pass event can give more than 1.461/(.616+1.461) posterior probability for one of two equally likely inputs. This includes mixtures and selection after the calibration.

## Stronger bound for deciding between any pair

For two unit inputs x,y put w = x ⊗ y and Dⱼ = Lⱼ ⊗ I − I ⊗ Lⱼ. The differences of their j-th phase moments are dⱼ = w†Dⱼw. The second integer check gives

    M = Σⱼ₌₁…₂₀ (Dⱼ†Dⱼ + DⱼDⱼ†) < .25 I.

By Cauchy–Schwarz applied to Dⱼ and Dⱼ†, Σ |dⱼ|² ≤ w†Mw/2 < 1/8. The Fourier coefficients hⱼ of p at positive indices satisfy 2 Σ |hⱼ|² = mean(p²) − q² ≤ q(1−q) ≤ 1/4. Thus the pass rates differ by at most 2‖h‖‖d‖ < 1/4. The result extends by convexity to arbitrary mixtures. Any grouping of phase-only reports into two decisions is another allowed p. For equal priors the correct decision rate is at most half of one plus this difference.

### Accuracy of the two bounds

Allow 10⁻⁷ absolute error per reported probability, including rounding. Each complex entry costs at most 3 × 10⁻⁷. In G the 440 uncertain entries per row give operator error at most .000132. The integer check reserves this margin on both sides. For each Dⱼ the operator error is at most e = 2 × 22 × 3 × 10⁻⁷. Since ‖Dⱼ‖ ≤ 2, the M error is at most 40(4+e)e < .003. The stored comparisons give M < .247 I before this allowance.

For each inequality the test proposes a triangular factor by floating point and rounds it to units of 10⁻⁸. It verifies strict positive diagonal dominance of the remaining Hermitian difference with bounded integer arithmetic. This certifies the implications of the deposited rates with the stated uncertainty. Preparation quality, phase locking and measurement precision are hypotheses.

The result limits a proposed short observation of a breakup price. It leaves internal probes, repeated trials, longer free runs, and a possible stationary component with little launch weight open. A separate price for either nine and an energy threshold of escape remain undetermined.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_15
.venv/bin/python -B -W error -m "$p.phase_price" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_phase_price"
~~~

Omit `--mounted` to use the deposited chart.
