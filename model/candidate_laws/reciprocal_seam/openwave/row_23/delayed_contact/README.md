# When does a charged pair change the transfer between two other charges?

**Observer 1 detects the largest transfer when observer 10 drives the comparison near the independently measured charge-transfer frequency of observer 25.** In a fixed bank of 256 contact times, doubling the drive frequency from 0.030145 to 0.060290 radians per record changes the normalized electric transfer from **0.012874 to 0.063441**. Doubling it again gives **0.020440**. The bare charge, geometry, final contact and detector are identical. The detector receives no outcomes from the middle pair.

The drive is a difference between preparations of **real sharp charge pulses**. Its signed mean is sinusoidal. An individual copy receives one pulse or none. No fractional charge or continuously oscillating current on one copy is assumed. The effect is the frequency response of an installed material comparison. Its line comes from the free phase between two ways of carrying the same charge. Making a copy of which way the charge went removes the delayed signal. The material must be contacted again to emit that signal.

**OW-23 remains Open.** Fixing the first contact at record two removes the robust peak. A single coherent wait gives one differential gain for every waveform. The variation above depends on the distribution of contact times. [Fixed-split control](#one-split-or-a-bank-of-splits)

[Fixed-time preparation](DRIVE_DESIGN.md) · [B records](drive.json) · [Two-charge test](TRANSFER.md) · [Exact delay calculation and line bound](PROOF.md) · [Calibration records](controls.json) · [Reproduce](#reproduction)

## What is being tested?

[OW-23](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md#L127) asks whether a coupling varies with scale and identifies an onset. [The maintainers](https://github.com/openwave-labs/openwave/issues/783#issuecomment-7554634690) allow another physical origin. Here the coupling is the **additional electric transfer between two distinct probes through a specified intermediate material**, per unit local electric phase and per calibrated emitted charge. The scale is the frequency of the incident signed comparison on that material's clock. An independent charged transition predicts which drive gives the stronger response. The bare interaction and the directly propagated term are separately measured.

The signal reaches two different instruments. A separate [charged receiver](TRANSFER.md) sees the effect in its own probabilities and phase. Removing the late detector turn, integrating for twice as long, doubling the first exposure, reversing sender and material, and using a different input waveform all leave the preferred frequency tied to the same charged transition for each material. The material contact transfers charge and changes a signed comparison elsewhere. A constant coefficient acting on the calibrated local drive would have one gain at every setting.

**Scope for the row.** This is a frequency-dependent transfer in a specified contacted medium. At M = 25 the resonance is at the lowest principal frequency among the three tested charge transfers. A frequency-independent gain for each fixed split still predicts all the small-signal results. This leaves the intrinsic coupling unestablished. There is no identification with the lightest charged particle of the entire law, a physical core radius, a vacuum renormalization curve or a fixed momentum threshold. The [uncontacted comparison](../pair_response/README.md) gives the bare interaction. A general identification of this material response with running gauge strength remains open. The contact schedule, local quantization, action scale, preparation and clock convention are supplied. The frequency dependence and held transfers are computed consequences.

## Source, contacts and receiver

Use the [registered complete Level 1 sphere](../pair_response/README.md#which-observers-compare-what) of release `20261203-electric-seams-v1`, seed 2026120113, mounted manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The three strict services are 1 and 3 at rank 36 on seam 4, 10 and 11 at rank 32 on seam 19 and 25 and 66 at rank 8 on seam 38. The [prior study](../pair_response/DESIGN.md) gives the reduction of the strict column with its private collar coin. The [Collider export](https://github.com/muellerberndt/large-defect-collider/blob/c8c80afcab1a87d49903cde87551c23c98fd5aa2/science/pair_field/export_pairs.mjs) fixes the words and links. The c1 contact J swaps the blank with the strict image, fixing the orthogonal combination in the sign convention that absorbs the singlet minus. The return uses its adjoint. These are the [registered apparatus assumptions](../../../SPEC.md#declared-construction). The released primary services do not apply these contacts after formation.

Herald unchanged words on all three pairs, probability 1/8. The starting change in link readings is zero. Run all trials on fresh copies. A is 10 or 25, M is the other and B is 1. Owners compare matched record counts under c3 and c6, starting at preparation. The finite extension permits up to 269 elapsed records and has no other scheduled services. The field step, bracket, seam-local action with κ = 18 and initial Gaussian use c2 through c5.

1. **A sends a pulse.** At record j exchange its two differently charged weak words across their enrolled link and exchange them back one record later. One transfer writes three electric thirds and the other reverses it. The intervening field step leaves a propagating difference. The bookings use the supplied dressed full exchange and the corresponding inverse. Any common phase on a sharp itinerary cancels. One preparation may instead send nothing.
2. **M carries the memory.** Set T = N+2. The measurement bank contains one copy for each split time k = 2 through T−1 with equal weights at every drive setting. The moment of the split is independent of A. At k run J. The two charge alternatives then evolve freely. At T run the inverse with **zero added phase**. Trace all material outcomes. Control copies omit the final operation or retain a private record of the intermediate charge word. No final phase is selected from the drive.
3. **B compares the results.** Eleven records after T compare the mean signed seam reading on the contacted and omitted preparations. The independently measured response to a sharp M transfer of that age is F. The held predictor uses no B data from a joint run.

### How the incoming frequency is chosen

Let $e(n)$ be M's signed electric comparison after one isolated A transfer, zero before launch. The outgoing and returning transfers give the response $h(n)=e(n)-e(n-1)$. In both orientations the first nonzero sample is $h(2)$. The [preparation](drive.py) solves the triangular equations

$$\sum_{j=0}^r w_j h(r+2-j)=s_r,\qquad
s_r=10^{-4}\exp[i\nu(N-1-r)],\qquad 0\le r<N.$$

The real and imaginary parts are two separate preparations. In each compare the positive and negative parts of the weights. Each nonnegative part is an actual distribution over single pulse times j with the remaining probability assigned to silence. Even the sum of all complex magnitudes is below 0.237. The measured calibration chose the best conditioned sender and intermediate pair of the three available choices before running the new bank. The [design](DRIVE_DESIGN.md) records the other inversion costs. The frequency is an advance in radians per comparison record of M, calibrated on the local waveform. The input change occurs before any read at B.

For each split, the calibrated complex phase difference between these ensembles is
$S_k=g\sum_{r=k-2}^{N-1}s_r$, with $g=2\Theta_M(1)/3$ from the isolated first phase. Form the real and imaginary differences of B means, each with the omitted control subtracted. Call this complex result D. The dimensionless transfer is

$$G_N(\nu)=\frac{D}{F\,N^{-1}\sum_{k=2}^{T-1}S_k}.$$

This removes the propagation to B, the strength of the local waveform, its integration interval and the known distribution of the split. A material with one constant slope c per integrated phase gives $G_N=c$ identically. None of the arms needs to know another arm's outcome to run.

### Held prediction

The [isolated comparison](controls.json) gives $v_t$, the free coherence of M in the ket sign convention. For one pulse at j, set $t=T-k$ and $x_{jk}=g[e(T-j-1)-e(k-j-1)]$. The phase sum telescopes. The moved outcome after recombination has probability

$$p_{jk}=\frac{1-\operatorname{Re}(v_t e^{-ix_{jk}})}8.$$

The two amplitudes in the moved arm are +1/4 and −1/4. Their field overlap is the isolated coherence times the pulse turn, by the [displacement identity](../pair_response/INCIDENT.md#exact-small-signal-prediction). Without recombination the moved probability is 1/4. Marking the word kills the cross term and gives 1/8. The final contact changes the electric seam by the displacement per transfer times the change of the moved projector. Linearity of the subsequent mean propagates this by F. Thus the prediction for D is $F\sum_j w_j N^{-1}\sum_k(p_{jk}-p_{\varnothing k})$, where silence sets $x=0$. This formula is exact for these mixtures. The small-signal prediction replaces the parenthesis by $-x_{jk}\operatorname{Im}v_t/8$. The [acquisition](drive.py) instead propagates both whole histories and traces their actual seam quadratures before averaging.

| A → M → B | N | Half rate | Charged rate | Twice rate |
| --- | ---: | ---: | ---: | ---: |
| 10 → 25 → 1 | 128 | 0.013279 | 0.067841 | 0.020029 |
| 10 → 25 → 1 | 256 | 0.012874 | 0.063441 | 0.020440 |
| 25 → 10 → 1 | 128 | 0.010669 | 0.069189 | 0.023564 |
| 25 → 10 → 1 | 256 | 0.012886 | 0.061068 | 0.020411 |

The table gives $|G_N|$. The M rates are **0.06029014** and **0.06153672** radians per record respectively. For 10 → 25 → 1 at N = 256, the three raw $|D|$ values are $1.97\times10^{-8}$, $5.49\times10^{-8}$ and $9.06\times10^{-9}$ electric thirds. The [receiver-only calculation](receiver.py) predicts all twelve complex gains within $1.20\times10^{-6}$. The largest difference between the exact mixture prediction and weak response is 0.000289. Marking the intermediate word gives zero analytically and less than 0.000004 from the rounded records. The strongest off-line gain is at least 0.0406 below the charged-rate gain in every bank. This is a choice among the three tested frequencies. The [all-delay bound](PROOF.md) explains why a unique dominant line persists independently of a finite Fourier window.

The comparison uses calculated probabilities and signed means. There are no laboratory shots. With one division of $10^{-12}$ on each B mean, at most eight divisions enter D. All $|F\operatorname{mean}(S)|$ exceed $4\times10^{-7}$. The resulting gain error is below 0.000021. The preparation probabilities are the commanded values from the rounded calibration. A one-division error in either impulse sample changes the signed waveform by at most $2\times10^{-12}\sum|w_j|$. Even accumulated across 256 samples this changes the normalization by less than a part per million. These sensitivity estimates presume ideal independent timing, pulse preparation and c1 coherence. A noisy implementation requires its own resolution check.

## One split or a bank of splits?

The [control requested in review](FIXED_DESIGN.md) keeps the very same launch probabilities and the same final time. In the [direct acquisition](fixed.py) keep only the k = 2 split before averaging over the pulses. This is an alternative preparation. Its earlier uniform bank is also regenerated to verify the match.

| A → M → B | N | Half rate | Charged rate | Twice rate | Signed differential slope |
| --- | ---: | ---: | ---: | ---: | ---: |
| 10 → 25 → 1 | 128 | 0.118531 | 0.118528 | 0.118461 | +0.118621 |
| 10 → 25 → 1 | 256 | 0.033479 | 0.033533 | 0.032086 | +0.032735 |
| 25 → 10 → 1 | 128 | 0.119241 | 0.119241 | 0.119250 | +0.119226 |
| 25 → 10 → 1 | 256 | 0.004389 | 0.004337 | 0.009080 | −0.005160 |

The first three numbers on each line are magnitudes of finite-pulse gains. The last column gives the derivative with respect to integrated phase for a weak pulse. All twelve [fixed-split measurements](fixed.json) agree with the finite pulse calculation within $1.11\times10^{-6}$ in complex gain. The smallest denominator exceeds $2.3\times10^{-7}$, giving an eight-division uncertainty below 0.000035. A finite turn can change the complex gain by up to 0.0138 relative to its slope. Differences between the finite-pulse columns do not give a robust peak at the charged rate.

For any fixed split k the displayed moved probability depends on the waveform only through x, its accumulated phase during this wait. Differentiation at x = 0 gives $b_k=-\operatorname{Im}v_{T-k}/8$. Every input frequency and every pulse shape with a nonzero integrated phase on this contact has that same differential gain. A waveform of zero integrated phase has zero first-order response and no resolved quotient. The uniform bank instead gives

$$G_N^{\rm weak}(\nu)=\frac{\sum_k b_k S_k(\nu)}{\sum_k S_k(\nu)}.$$

Changing the incident frequency changes which wait durations contribute. The clock dependence of $b_k$ is a physical consequence of charged coherence and the response reaches B. The weighting of the durations is an apparatus choice. Thus all these results admit one bare vertex with charge memory and no running of that vertex. The test establishes this distinction for coherent field displacements, sharp launched pulses and the specified two contacts. Other sources and operations require their own comparison.

## Reproduction

From the RER root use Python with NumPy and SciPy, Node and sibling Collider at `c8c80afcab1a87d49903cde87551c23c98fd5aa2`. The first five commands replay the calibrated histories against the receipts and check the mounted manifest. Add `--archive-only` to those five to use the authenticated checked-in archive. The last three are standard-library decoders. They import no simulator. Replays reuse the [previous acquisition](../pair_response/measure.py) for validation and the optical chart. The two calculations of the histories share their chart reconstruction.

~~~sh
p=model/candidate_laws/reciprocal_seam/openwave/row_23/delayed_contact
OPENBLAS_NUM_THREADS=1 python3 -B "$p/acquire.py"
OPENBLAS_NUM_THREADS=1 python3 -B "$p/transfer.py"
OPENBLAS_NUM_THREADS=1 python3 -B "$p/controls.py"
OPENBLAS_NUM_THREADS=1 python3 -B "$p/drive.py"
OPENBLAS_NUM_THREADS=1 python3 -B "$p/fixed.py"
python3 -B "$p/read.py"
python3 -B "$p/decode.py"
python3 -B "$p/receiver.py"
~~~
