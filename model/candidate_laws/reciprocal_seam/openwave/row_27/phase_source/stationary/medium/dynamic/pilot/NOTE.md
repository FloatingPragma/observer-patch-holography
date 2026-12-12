# Following one pulse through the transparent pairs

**The tagged pulse registers later and its wave normal turns toward A.** These are finite changes in the transmitted phase readings of a five-face array. The calculation carries the electric writes all the way to the receivers. It needs no ray approximation. The pulse also changes shape substantially.

[Apparatus and propagation](strip.py) · [Sender, blank and array traces](traces.json) · [Controls and independent mode check](test_strip.py) · [Three-contact calibration](../NOTE.md)

## The flight

Keep the [matched source](../NOTE.md#one-source-one-contact-at-each-exterior-station) at the origin with the same sharp opening probabilities in both arms and work contrast $0.686764646$. Use the paired field comparisons, face pitches and six source rotations of that test. A row of exterior stations occupies the 41 face centres $(x,0)$ for integer $28\le x\le68$ in Cartesian coordinates. Each uses the same two stocks, compensators, apertures and transparency calibration. Start stations uniformly from comparison 334 on one run and 392 on another. Do not count earlier starts. This interval has a real leading edge, so the vanishing linear response of the indefinitely renewed isolated medium need not hold at that edge. The incident calibration uses the same interval in both source arms.

Take the derivative in placement probability $\rho$ per face per start slot, source exposure rate $\epsilon$ and signed pilot amplitude. All reported changes are **per unit $\rho\epsilon$**, high work minus reference, in the linear pilot reading. The derivative in placement probability sums one station at a time, with each orientation weighted by $1/6$. Source and placement effects at zero pilot amplitude are subtracted. The detector reads $M=-B=C^\top U$ on a face. Only the response to a signed pilot is compared. Use separate copies for its two quadratures.

Write $a=\sqrt3/2$ for the height between rows. For travel sign $\sigma=\pm1$, register the incident packet on the line $y=-2\sigma a$ and receive at $(48+j,4\sigma a)$ for $j=-2,-1,0,1,2$. Count local slots $t=0,\ldots,37$ from the start of the row. The free waveform at height $y$ is

$$
 M_t(y)=\sum_k w_k e^{i k(\sigma y-4a)-i\omega_k(t-21)},\quad
 \lambda_k=8\sin^2(ak/2),\qquad 2\sin(\omega_k/2)=\sqrt{\lambda_k}/3.
$$

Take 81 equally spaced $k$ from 0.15 to 3.2 radians per pitch. Normalize $w_k$ proportional to $\exp[-(k-1.45)^2/(2\cdot0.46^2)]$ to sum to one. The other band uses centre 1.2 and width 0.38. The sender's incident calibration peaks at slot 6 and the free detector peaks at slot 21. Neither peak location is used to measure the delay. The two initial loop pulses of the [pilot preparation](../NOTE.md#set-the-pair-with-one-incident-frequency) can set the incoming wave on the finite past cone before slot zero. A source insertion influenced by this pilot cannot reach the detector within the record. The nearest detector is at least 44 horizontal pitches from either active source contact's faces and there are at most 39 steps from pilot preparation. One step advances at most one pitch.

For each $k$, $U=C M/\lambda_k$ gives the incident integrated electric readings. For the exterior seam with neighbouring face offsets $u_i,u_{i+1}$, subtract the two face amplitudes in this order. Apply the [retarded history derivative](../NOTE.md#how-the-same-source-changes-the-current) to the last three readings. At slots 0 and 1 retain only the starts already made. This gives the electric current $J_t$ including every allowed path. The change at the detector is obtained from zero initial differences by

$$
 \delta M_{t+1}=2\delta M_t-\delta M_{t-1}
 -\tfrac19 C^\top C\,\delta M_t+\tfrac13 C^\top J_t .
$$

A seam feeds its two faces with opposite signs. The simulated square has a margin exceeding the number of propagated steps, so wrap-around cannot enter. The [mode check](test_strip.py) independently propagates a single signed write through the triangular dispersion to each detector.

## Reading the same signal twice

Let $m$ be the free detector trace. The calibration templates are $d=-\partial_t m$ for a delay, and $q$ obtained by multiplying each component by $ik$ for an increase in the horizontal component of the unit wave normal. Reflection symmetry makes the dispersion derivative under this small rotation zero. Apply the delay detector to $v=\delta M_{j=0}$ and the angle detector to $v=\sum_j j\delta M_j/10$. Both use all 38 samples from the same transmitted packet.

For phase measurements take $P(v)=\operatorname{Im}(\overline{\hat m}\,\hat v)$ at every positive temporal bin in the field band, bins 1 through 6 with the positive-exponent transform. For template $r=d$ or $q$ report $P(v)\cdot P(r)/\|P(r)\|^2$. This cancels an in-phase gain in each bin. The [tests](test_strip.py) recover injected translations and bearings of either sign. A negative angle points to decreasing $x$, hence toward A for either travel direction.

| Start | Direction | Phase delay in comparisons | Angle in radians | Packet translation in comparisons |
|---:|---:|---:|---:|---:|
| 334 | + | $1.34952\,10^{-8}$ | $-1.17715\,10^{-10}$ | $1.22710\,10^{-8}$ |
| 392 | + | $1.35682\,10^{-8}$ | $-1.20021\,10^{-10}$ | $1.23235\,10^{-8}$ |
| 334 | − | $1.34946\,10^{-8}$ | $-1.17671\,10^{-10}$ | $1.22703\,10^{-8}$ |
| 392 | − | $1.35670\,10^{-8}$ | $-1.19933\,10^{-10}$ | $1.23221\,10^{-8}$ |

The phase residual norm divided by the corresponding phase change is below 4.8% for delay and 7.0% for bearing. The last column projects the entire complex signal on $d$ after removing a free complex multiple of $m$. Its residual is **93.5–93.6% of the gain-corrected perturbation**. The full array slope has a 64% residual against $q$. These are fractions of changes, not of the original signal. The measured quadratures distinguish delay and tilt within a dispersive response. A rigidly translated or rotated copy is a poor description of the whole change. The centroid of $|M|^2$ calibrated on a translation also moves later, by $1.2774$–$1.2827$ times $10^{-8}$ comparisons.

## Checks that separate the effects

* With the row blocked the additional signal vanishes. As a timing check, allowing the first source exposure only at slot 12 leaves at most 24 comparisons before the last row current. The replay checks that the retarded imaginary kernel on **every** tested link is exactly zero through that lag.
* Reversing travel keeps both signs. Moving A to the opposite side by central inversion keeps the delay and reverses the horizontal angle. Using the second band still gives later arrival and inward tilt.
* Copying the central station's entire response uniformly across the strip retains the delay and reduces the phase tilt below $5\times10^{-18}$ radians. This diagnostic removes the measured gradient.
* Preparing every pair with positive relative sign reverses both effects. The negative sign alone preserves them. The main mixture was set by the isolated transparency test before using the source.

This establishes two simultaneous receiver readings in a prescribed material instrument on the regular chart. The numbers are derivatives of simulated means, with no finite-sample resolution claim. A single row of renewing pairs does not supply a naturally occurring bulk medium, a universal gravitational strength or a common proper clock. The [long-wave ray forecast](../NOTE.md#what-an-array-would-record) concerns a different, extended geometry.

Run from RER with NumPy, SciPy and SymPy available.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.medium.dynamic.pilot
python3 -B -m "$m.strip" --verify
python3 -B -m pytest -q -p no:cacheprovider -W error "${m//.//}"
~~~
