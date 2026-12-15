# Can a charged return inherit an energy scale from the supplier?

**One link resolves three different population orders in the same reflection sector.** The frequencies stay fixed. No assignment of whole turns or temperature conversion makes the three ordered sets thermal for a single energy. This tests a proposed calibration from the [switch supplier](action_bank.md), with a positive control that passes.

[Calculated records](action_balance.json) · [Calculation](action_balance.py) · [Independent projector checks](test_action_balance.py)

## 2a · One pair of observers

On the [two-lower Level 4 guide](charged_edge.md) use release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Each A then B sweep takes two matched continuing records including waits. The comparisons are calculated follow-ups with the same fixed exterior. Supply the uniform sharp launch over 66 placements, and record the **whole initial A price** e on the calibrated 16-label projectors before the first A. This supplied measurement distinguishes eigenprices. Separate readings of electric squares and exchange signs would in general disturb one another.

On all trials use the initial score 1, e, exp(−βe) or the indicator of the lowest price, including the zeros. These are reweightings of the same raw comparison. For the exponential choice the initial weighted ensemble is exp(−βH_A)/66, by projection of the uniform mixture. β is an analysis setting in inverse angular price units. No heat bath or physical temperature has been established.

Wait a random number of sweeps, then 2964 and 2996 compare X=E₁/3 on their shared link. Use three settings on fresh trials.

* **S.** Choose σ uniformly from ±1. Ask just whether X=σ. Score σ on yes and −σ on no. Keep coherence within each answer.
* **R.** Take half the difference between opposite nine-unit pulses around cut 1 during A, closed before B. This waiting link gives exp(∓iX/2) up to a common phase under the [loop calibration](charged_edge.md).
* **D.** Repeat R after asking whether X=0, keeping both answers without recording which nonzero value occurred.

Multiply by the initial score and terminal X after n further sweeps including the pulsed sweep. Use independent waits before and after the intervention, each one plus the sum of eighteen uniform integers from 0 to 65535. Multiply by exp(−inΩ) before averaging. No trial needs coherent control of the elapsed time.

## What the two signs determine

Let F have eigenvalues exp(−iωᵢ), ordered from zero as in [the phase comparison](action_ramp.md). The first wait suppresses coherence between distinct modes. Write yᵢ for their unnormalized weighted populations. S sends the weighted input ρ to (Xρ+ρX)/2 by the binary projection rule. By the [integer pulse identity](action_gaps.md) the combination

    J = (R−D)/sin(.5) + 2D/sin(1)

uses the first variation −i[X,ρ]. At the isolated line Ω near ωⱼ−ωᵢ the two complex means S−iJ/2 and S+iJ/2 therefore give yᵢ and yⱼ times the **same** window factor and |Xᵢⱼ|². Their log magnitude ratio reads log(yᵢ/yⱼ). A common gain cancels. The relative gain of the signed detector and the pulse comparisons still requires calibration. Measuring X sharply at the first stop would erase some of the required coherences.

| Initial score | 20→25 at .35272225 | 20→26 at .43199533 | 25→26 at .07927308 |
|---|---:|---:|---:|
| Uniform | 0 | 0 | 0 |
| β=1 | .606801 | .361291 | −.245510 |
| β=4 | .599259 | 1.248093 | .648834 |
| β≈2.583137 | .782074 | .782074 | 0 |
| Lowest price only | −.224117 | 3.432736 | 3.656853 |

The two longer-frequency lines predict the third by subtracting column one from column two. Solving for equality of those columns gives the displayed crossing, checked on the third line. These settings were selected on the calibrated model. At the crossing both directed weights on 25→26 exceed .0000105. The reconstructed signed response J goes through zero at **unchanged** transition frequency, oscillator strength and electric coefficient. The raw pulse contrast R can remain nonzero. Ignoring the supplier label makes every reconstructed J vanish. As a positive control, supplying probabilities proportional to exp(−βωᵢ) on the chosen branch gives β times the three gaps at both β=.5 and 1.

## Which energy calibration fails?

For any fixed energy εᵢ with equilibrium detailed balance, the log ratios must be β_eff(εⱼ−εᵢ). This allows unknown β_eff at each setting, even negative. The first column keeps the same positive sign between 1 and 4 and the last reverses. This excludes **any** such fixed ordering, even with unrestricted whole turns, a common stock offset and an arbitrary normalization within each reflection sector. All three modes are even. A generator of the sweep shares its eigenvectors because the multipliers are simple.

There is also a local test of the calibration. Divide each directed weight scored by e by its uniform counterpart. This reads the mean A price conditional on the resolved mode. The three means are 1.152156, 1.851107 and 1.671827. Their differences are the derivatives of the log ratios at β=0. Thus 25→26 starts with slope −.179281. If the temperature conversion were linear, this variation would have to persist. In fact the probabilities of the lowest A label conditional on these modes are all positive, .030387, .038021 and .000981. Factoring out the common lowest exponential proves that every log ratio stays bounded as β increases without limit.

**Resolution.** Under the [same spectral calibration](action_ramp.md), competing signed gaps miss these windows by over .00039. The unwanted post-window factor is below 1.3×10⁻²⁰ and the pre-window factor on unequal modes below 10⁻²⁶. The Hilbert–Schmidt bound on the raw line coefficient sum is one for scores bounded by one, since the uniform input has norm 1/√66 and X has norm at most √66. For score e multiply the bound by 4.1. Including leakage, an absolute error of 10⁻⁸ per complex raw mean costs under 2.2×10⁻⁸ per directed magnitude. Both magnitudes exceed 3.3×10⁻⁶ for the finite β rows, so the error per log ratio is below .014. This suffices for the sign reversal. The sharp indicator needs finer precision for the whole table. No achieved sample size is claimed.

**Scope.** Switching the active comparisons can drive the guide. A Gibbs weighting before release need not survive that work. This excludes using that supplier alone as an equilibrium energy standard for these free lines. It leaves open an independently calibrated receiver, other preparations and nonequilibrium energy assignments. The fixed two-lower inventory does not locate production of a charge, establish intrinsic running or weigh either baryon.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_23
.venv/bin/python -B -W error -m "$m.action_balance"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_action_balance"
~~~
