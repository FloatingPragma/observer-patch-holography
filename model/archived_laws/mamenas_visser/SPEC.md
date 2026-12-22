# Mamenas-Visser repair law and observer clock

Piotr Mamenas and Maarten Visser’s law assigns a six-level register to each of the 12 ports of an icosahedral cell with 30 seams and 20 faces. Two rank-three projectors $P_0,P_1$ resolve the register into two sectors. A port observer can commit its sector label and later compare it with a second reading. Within either sector the observer can also compare a phase with a prepared reference. [Implementation](candidate.py) · [Port calibration](../../experiments/mamenas_visser/README.md#declared-construction)

## Cosmological carrier input

The cosmological benchmark uses the uniform level-202 subdivision selected
by compared astronomical distances and clocks on the stated calibrated
branch. The law acts at the declared level of each experiment. The
cosmological census is exact, and computing native addresses uses the
certified local formation instrument. Horizon entropy attaches only
when the calibrated area and recoverable records refer to the same
physical horizon. [Whole-screen comparison](openwave/gravity_geometry/row28_level/README.md) ·
[Level-202 formation instrument](../../experiments/mamenas_visser_formation/sphere_slice.py)

## A booked seam

For port $p$, let $v_p$ be its unnormalized icosahedral coordinate, $\widehat{v}(x)=v\times x$, and $\sigma$ replace the golden ratio in the coordinates by its algebraic conjugate. The proposal allows a Hermitian $Q_p$. The registered experiments use $Q_p=0$. On an ordered seam $e=(a,b)$, set

$$
D_p=\mathrm{diag}\left(\widehat{v_p/2}+iQ_p,\quad \widehat{\sigma(v_p)/2}\right),
\qquad \Gamma_e=\tfrac{1}{2}(D_a+D_b),\qquad \Delta_e=\tfrac{i}{2}[D_a,D_b].
$$

Before service, the observers measure SWAP signs on independent pairs of copies from stocks $aa,bb,ab$. The mean signs give $\mathrm{tr}\rho_a^2,\mathrm{tr}\rho_b^2,\mathrm{tr}(\rho_a\rho_b)$. Their combination estimates the squared contrast $\Phi=\Vert\rho_a-\rho_b\Vert_{\mathrm{HS}}^2$. The observer publishes $s=\sqrt{\Phi}$, using the estimate clipped to $0\leq\Phi\leq2$ for a finite bank, and holds the recorded setting fixed during service. At $\theta=\pi/5$ the operators are

$$
H_{e,s}=is\Gamma_e+s^2\Delta_e,\qquad W_{e,s}=\exp(i\theta H_{e,s}),
\qquad K_{e,k}=W_{e,s}P_k .
$$

The unobserved one-port channel is $\mathcal T_{e,s}(X)=\sum_k K_{e,k}XK_{e,k}^\dagger$. Each addressed endpoint receives that channel, so the two-port operation is $\mathcal T_{e,s}\otimes\mathcal T_{e,s}$ at the shared setting. The Hermitian generator gives a unitary $W_{e,s}$, and $\sum_k K_{e,k}^\dagger K_{e,k}=I$. Re-estimating the contrast when the source changes describes the larger measurement-and-feedback experiment. [Fixed-contrast proof and mixture test](../../experiments/mamenas_visser/README.md#fixed-contrast-and-mixture-consistency)

## A committed record

For a sharp public outcome $E$ with projector $P_E$ on the delivered register $X$, the probability is $\mathrm{tr}(X P_E)$. A positive-probability outcome delivers $P_E X P_E/\mathrm{tr}(X P_E)$ to the next reader. Because $W_{e,s}$ preserves each registered sector, a committed sector label repeats with probability one for every real contrast in the booking range. A phase-sensitive measurement within that sector can still change with the seam orientation and contrast. [Repeat measurements](../../experiments/mamenas_visser/README.md#committed-records) · [Two-defect persistence](openwave/row_04/README.md)

## Time read from local seam completions

A port observer can prepare a polarized defect, release it and read its spin after a specified number of local seam completions. On one repeated seam, two independent simulated laboratories measured 0.25824 and 0.25804 radians after one completion against an ideal 0.25888. An unpolarized defect has constant one-time spin probabilities. Two observers who match their earlier and later readings can recover its rotation. These preparations use the candidate's own seam operations. [Native clock and controls](openwave/row_03/README.md)

The two triplets give distinct hands for comparing the same local bookings. At $Q_p=0$, write $u,v$ for the endpoint vectors in the enrolled triplet $b$. Its rotation vector is $-\theta[s(u+v)/4+s^2(u\times v)/8]$. The two terms are perpendicular. On every internal seam the two vectors have equal length and $\Vert u-v\Vert=2$, so $\Vert u\times v\Vert=\Vert u+v\Vert$. The single-step angle is therefore

$$
\gamma_b(s)=k_b f(s),\qquad k_b=\theta\Vert u+v\Vert/8,\qquad f(s)=s\sqrt{4+s^2}.
$$

The constant $k_b$ is the same on every internal seam of that triplet. Each step turns by less than $\pi$ throughout $0\le s\le\sqrt{2}$, so its angle has a unique reading from the rotation trace. Calibrating on one positive reference booking $s_*$ gives both hands the same accumulated reading $\sum_j f(s_j)/f(s_*)$ in reference visits. To read it from spin counts, the observer prepares positive spin along each of three axes and reads the three output components on separate copies at successive stops. If $R_j$ is the rotation reconstructed through stop $j$, the trace of $R_jR_{j-1}^{T}$ measures the angle of that step. Adding the steps retains the change of rotation axis when the seam changes. [Lean length identity and two-material rate comparison](openwave/row_03/MaterialClock.lean)

At the lower measured contrast, the two hands' final net angles give different elapsed estimates on 1,080 of the 1,200 ordered two-visit histories at a single port across the cell. On the bookings $(0,1),(0,5)$, decoding just the final rotation gave 1.854–1.870 and 1.073–1.153 reference visits. Reading both stops gave 1.989–2.011 and 1.931–2.072, containing the predicted two visits. When the second booking used the higher measured contrast, the readings were 2.501–2.524 and 2.442–2.587, containing the predicted 2.51293 visits. The intervals have simultaneous 99% coverage conditional on the public settings and are rounded outwards. Each stop uses $2^{30}$ simulated draws per preparation and analyzer in a registered local frame. This measures an ensemble duration for a shared booking history. From the RER root, run `.venv/bin/python -B -m model.experiments.mamenas_visser.clock_comparison` to reproduce the stored counts. [Executable comparison](../../experiments/mamenas_visser/clock_comparison.py) · [SWAP counts, spin counts and full intervals](../../experiments/mamenas_visser/clock_comparison.json)

Intercell service has a different calibration under the formation experiment's specified frame alignment. On the 20-cell board, eight of the 30 gateway seams pair antipodal port labels. For those labels $D_q=-D_p$, so both seam terms vanish and the spin hand holds at every contrast. Eighteen gateways pair next-nearest labels. Changing between the same two settings multiplies their two turn angles by 1.61614 and 1.45685. The other four gateways give the internal multiplier 1.51293 in both triplets. Establishing proper time for the Einstein construction calls for independent signal exchanges timed by these local observers and agreement on the same physical regions. [Gateway convention](../../experiments/mamenas_visser_formation/tables.py) · [Registered boards and calculated gateway rates](../../experiments/mamenas_visser/clock_comparison.json) · [Common-geometry premise](https://github.com/FloatingPragma/observer-patch-holography/blob/archive-2026-12-17/model/evaluation/EVIDENCE.md#g1)

## A clock made from shared records

Let $b_j\in\lbrace 0,1\rbrace$ be the accepted repair bit published at opportunity $j$ by the Interval Echo observer. The experiment supplies a listener that applies the same fixed $W_{e,s}$ to an enrolled triplet on a one and holds on a zero. After the word $b_1,\ldots,b_m$, the hand has undergone $W_{e,s}^{n}$ with $n=\sum_j b_j$. A superposition of two generator levels with gap $\Delta h$ therefore advances by $n\theta\Delta h$ radians modulo $2\pi$. On separately prepared copies, two calibrated detector settings read the cosine and sine of this phase.

The discrete tick and the sampled continuous hand refer to the same public event. Reading the phase alone requires a rate calibration and a range that resolves its winding. The registered generator specifies fractional exposures. Whole-tick records alone also admit generators that differ by an integer turn per tick. A modular-time interpretation further requires an appropriate reference population on the measured modes. [Reunion and half-tick controls](../../experiments/mamenas_visser/README.md#interval-echo-clock-comparison) · [Field and modular calibration](../../experiments/mamenas_visser/CLOCK_FIELD.md)
