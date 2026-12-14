# Do the inner and outer observers hear the same two beats?

**Both stations resolve two common frequencies in their local colour records.** Changing the preparation changes their strengths. With stable relative tick units, the first band limits a change of the lapse ratio to less than 0.272% if it tracks a shared unaliased phase. The second band gives 0.224% under the same assumption. This tests a clock interpretation of the [two boundaries](paired_shells.md).

[Simulation](pair_beat.py) · [Filter readings and raw checks](pair_beat.json) · [Direct instrument tests](test_pair_beat.py)

## 2a · Two measurements per trial

Use the [Level 4 relays](shared_relays.md) 291–290–481–483–480 from release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are simulated follow-ups. Use fresh copies of the [boundary preparations A and B](phase_capacity.md) **before** their pulse codes. Keep the same four contacts, exterior and common colour chart. A sweep is two continuing records at each holder, including any wait. Align releases to the same first matching. No periodic pulses are sent.

At 291 or 290 let L give −1 on a named colour and +1 on its undivided complement. First make a gentle binary measurement, with supplied Kraus operators

    M₊, M₋ = √[(I ± εL)/2],    ε = .05.

After n free sweeps read L sharply at the same station. Also perform the two cross trials, starting at one station and ending at the other, averaging the two directions. Keep every trial. For the frequency p of equal signs use C(n) = (2p−1)/ε.

The signed first branches give ε(Lρ+ρL)/2 by subtraction. Thus C is the symmetrized two-time correlation. Ignoring the outcome gives (1−q)ρ+qLρL with q=(1−√(1−ε²))/2 < .000626. This bounds the trace distance from the untouched release despite arbitrary later free evolution. The first reading is still an intervention. Reducing ε reduces disturbance and increases the precision needed. At ε=0 no signal can be decoded.

## A finite frequency test

Choose four independent uniform integers from 0 through 4095 and take n=|a+b−c−d|. Average C(n) cos(ωn) over this choice. The longest primary trial uses 8190 sweeps. Each station can form the local score with its own continuing records. The cross trials need the release correspondence.

| Preparation | ω, radians per two records | 291 | 290 | Cross average |
|---|---:|---:|---:|---:|
| A | 1.658604385 | .016569 | .016519 | −.011903 |
| B | 1.658604385 | .016917 | .016878 | −.012132 |
| A | 2.011366875 | .020727 | .042363 | −.027586 |
| B | 2.011366875 | .020738 | .042386 | −.027601 |

The frequencies were selected after inspecting the simulated spectrum. The support test uses no assumed peak amplitudes. Allow 10⁻⁶ absolute error on each equal-sign rate and 10⁻⁸ numerical allowance on a score, giving error ≤.00004001. The increase at 291 in the first band still exceeds .00026. As a timing control, count floor(1.01 n) actual sweeps in place of n, keeping the same filter labels. All six magnitudes per preparation fall below .0031 including errors. This deliberately slips the appointments. It does not change the law.

**Why a shared line is required.** In a joint eigenbasis of the stationary preparation and free sweep, take eigenvalues pᵢ and exp(iθᵢ). The symmetrized correlation is a Fourier sum on θᵢ−θⱼ. At each ordered pair the local weight for L is (pᵢ+pⱼ)|Lᵢⱼ|²/2. The weights sum to one. For the averaged cross trial replace the square by Re[L₁ᵢⱼ conjugate(L₂ᵢⱼ)]. Its absolute weights sum to at most one by Cauchy–Schwarz. Swapping indices reverses the frequency and preserves these real weights.

The four draws multiply each weight by the nonnegative filter, centred at ω by the cosine and frequency symmetry,

    K(t) = [sin(4096 t/2)/(4096 sin(t/2))]⁴,    K(0)=1.

For circular distance |t| between .001125 and π the filter is below .01125. Up to the first zero, 4096|t|/2 lies in [2.304,π]. The numerator decreases from sin(π−2.304) < .75 and the denominator exceeds 2.303. Their ratio to the fourth power is below .01125. From the first zero onwards the numerator is at most one and the denominator at least 4096 sin(π/4096), giving K < .01027. The test checks both estimates by rational sine bounds.

Each cross magnitude exceeds .0118 including errors, so at least one transition in each band contributes to **both** local readings. An [independent calibration](full_branches.md) puts all candidate gaps in those bands within 10⁻⁸ of the listed centres, including allowed three-colour sectors after the first measurement. Several transitions can share a gap. No individual transition is identified.

The replay accelerates the correlation sums using the full 243-word sweep. The checks independently propagate the two actual first branches at seven stops, including the longest primary trial. The receipt divides integer rates and scores by 10¹⁰. These are ensemble requirements with calibrated detectors. No such horizon or statistical precision is claimed in the archive.

## 2b · What the two clocks could exclude

In each stationary interpretation use inner 290 and outer 291. Suppose one selected band follows a common phase of a static time coordinate over the trials, with no sample alias. Its frequency in that coordinate may differ between preparations. Let τ denote each station's uniform proper duration per record and N its lapse in the same coordinate. For coordinate frequency Ω the observed phase increment per sweep is 2Ωτ/N. Hence with z=N_outer/N_inner and g=τ_outer/τ_inner,

    ω_inner / ω_outer = z/g.

For each centre ω the cross-preparation ratio (z_B/z_A)/(g_B/g_A) lies between 1/L and L where L=[(ω+.001125)/(ω−.001125)]². The two upper bounds are 1.00272 and 1.00224. With a stable clock gain the [zero-offset shell prediction](paired_shells.md) above 1.0119 is incompatible with either comparison. Keeping that prediction and the second band's phase identification would require g_B/g_A > 1.0096.

The same finite exchange calendar generates both signals. Its common spectral lines can reflect that scheduling. The result supplies no independent conversion from continuing counts to proper time. A different relative clock calibration, different phase identification, or unresolved winding can evade the test. For example replacing ω by 2π−ω leaves every real cosine identical. This comparison uses no optical flight and gives no gravitational bearing.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.pair_beat"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_pair_beat" "$p.test_phase_capacity"
~~~
