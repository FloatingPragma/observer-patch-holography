# Can a local modular charge act as a coupling meter?

**Keep the same charge transfer and discard one bystander's answer. A nearly twofold difference in apparent gain between two frequencies disappears.** In a further trial the total transfer contrast vanishes while the modular contrast is .000619 nats. A changed interaction breaks that cancellation on the very same preparation.

[Terminal frequencies](modular_current.json) · [Reconstruction](modular_current.py) · [Prediction and entropy checks](test_modular_current.py) · [Inactive pair readings](charged_ports.md) · [Independent crossing test](matched_return.md)

## Prepare once and ask three questions

Use the same registered v4 follow-up on the Level 202 ten from 1557806147 to 1557806862, radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Keep fixed exterior, writes and parked faces. The reference lines x in N and t₁,t₂ in P are those of the [two-port trial](charged_ports.md). The labels refer to the charge of the first nine. Both orders have the same whole stock. Each participating holder counts four continuing entries A,B,C,D from release, including waits.

Prepare (x + φ t)/√2 at the same phase convention as before, for φ = 1,−1,−i,i. Run one sweep with **contact 8 restored on C**. Holders 1557806850 and 1557806862 report LU, UL or neither, listing the companion last. L is a lower, U an upper. For the first two outcomes retain a yes/no from 1557806851 at the same stop. Compare the questions “positive?” and “upper?” on separate copies. Also add the two answers together, which drops the bystander. Keep misses. The receipt lists launch, order, answer and phase. Read the complex contrast of UL frequencies in each answer i,

    Yᵢ = [Pr(1) − Pr(−1) + i Pr(−i) − i Pr(i)] / 2.

The LU contrast is −Yᵢ. Only the LU/UL pair can take a common output from both companion sectors during that visit. Their summed weight is conserved on C and D. Thus the remaining outcome has zero contrast. With contact 8 held there is no signal. Averaging either opposite-phase pair gives the same population control as deleting coherence between N and P.

## A prediction without a modular assumption

Use the earlier sign contrasts zᵢ of each t at **one held sweep**. They include two waits on link 8, C and D. Let U₈ be its registered two-word matrix and δ = 9/108 the electric price of the UL order relative to LU. Neither holder 7 nor the pair is touched by any other exchange during C or D. All other phases and operations agree on the matching branches. Thus

    Yᵢ = κ zᵢ,    κ = exp(2iδ) conj(U₈[UL,LU]) U₈[UL,UL].

This follows by expanding the UL probability and comparing the cross term to the held exchange sign. The two waits explain the positive phase. Infer κ from just the first line's **summed** Y divided by its summed z. It is .056689 − .496776 i. This predicts both answers on the second line, also for the other bystander question. No angle or price is fitted in the second trial. The source matrix independently gives the same κ. This complex coefficient is a one-visit interference response.

## One reference, two different readings

Use a stationary mixture under the **held** sweep with weights 1/2, 1/4, 1/4 on x,t₁,t₂. This is supplied independently of the active intervention. For each answer i call the LU probability on x nᵢ, and the average UL probability over t₁,t₂ pᵢ. The earlier opening measures nᵢ. On each coherent line trial twice the sum of both old sign frequencies minus nᵢ gives that line's UL probability.

On this finite record the modular generator is minus the logarithm of the reference probabilities. Its UL minus LU price is kᵢ = log(nᵢ/pᵢ). The signed change of its mean is therefore M = Σ kᵢ Yᵢ. This is also directly an entropy comparison. Mix a small fraction s of each terminal distribution into the same reference on fresh trials. Differentiate the Shannon entropy from the right at s = 0 and take the same phase contrast. All reference probabilities are positive. Differentiation gives M, including the zero contrast of the miss. The [test](test_modular_current.py) also differences the entropies themselves. This statement concerns the measured outcomes. It does not identify a material Hamiltonian with their modular generator.

| Answer retained at 7 | M / ΣY at −.001375839 | M / ΣY at +.012760746 |
|---|---:|---:|
| Positive | −1.001514 + .020013 i | −.525913 − .022664 i |
| Upper | −.627711 − .006566 i | −.615583 − .001685 i |
| Neither question retained | −.621216 | −.621216 |

The frequencies are the signed angles per held sweep measured by the [earlier clock](charged_ports.md). The complex ratios compare the two phase quadratures. For either binary split the two rows of z span both answers, with smallest singular value above .001. Thus a scalar relation M = k ΣY on both lines would require k₁ = k₂ = k. For the positive question these prices are −.572157 and −.965549. Dropping the answer **before** forming the modular generator instead gives log(Σn/Σp) for every input. Changing the reference weights also changes these numbers.

## Nulling the charge contrast

Let a and b be the summed held z on t₁ and t₂. Prepare the additional P component

    t = (b t₁ − a t₂) / sqrt(|a|²+|b|²).

Use the original two-line signs to choose this preparation, with no restored readings. By linearity the aggregate Y must vanish. This null concerns the phase contrast, not the incidence of UL. At the terminal stop |ΣY| is below 10⁻¹². The two opposing contrasts have magnitude .001573 with the positive answer retained. They give |M| = .000619, compared with less than .000018 on the upper question. No finite scalar times the aggregate transfer yields that first reading in the ideal cancellation.

In the [changed contact](matched_return.md) halve the exchange coefficient at 8 only when 7 is positive, coherently. The aggregate contrast now has magnitude .000461 on the same launch. This receptor can see a departure from a common transfer coefficient. Such a departure could arise from a spectator, without any frequency-dependent bare interaction.

**Resolution.** Conditional on matched phases, settings and line preparations, allow 10⁻⁸ per probability including rounding. A Y costs √2 times this, a z costs 2√2 times this. Since |a| > .0026, κ costs less than .000023 and a held Y with |zᵢ| < .017 costs less than .00000042 in prediction. For the cancelling launch use the actual coefficients computed from the stored signs. Their norm is one, so the residual aggregate z from calibration costs at most 8 × 10⁻⁸. Including terminal errors still gives a null tolerance below 10⁻⁷. Since nᵢ > .005 and pᵢ > .009 with errors at most one and five probability units, each kᵢ costs less than .000008. Using Σ|Yᵢ| < .0093, |kᵢ| < .97 and |ΣY| > .0013 on the original lines, each displayed ratio costs less than .00011. These are required precisions on simulated trials.

The calculation distinguishes a change of the observed modular response from a change of the charge interaction. A selected pair of transitions against a companion does not fix the lightest free charge or an intrinsic onset for [OW-23](../row_23/README.md).

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -W error -m "$p.modular_current"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true -p no:cacheprovider --pyargs "$p.test_modular_current"
~~~
