# Arrival time and bearing of one packet

**The same transmitted pulse arrives later and its wave normal turns toward the higher-work source.** The time reading is the first moment of the received intensity on the observers' paired field counters. An arbitrary common phase shift gives zero change on that detector. A second detector compares the transverse phase of the same signal at two stations.

[Two-band check](../dispersion/NOTE.md) · [Echo on one clock](echo/NOTE.md) · [Propagation limit](LIMIT.md) · [Packet and detector replay](packet.py) · [Causal integration](causal.py) · [Traces and numbers](traces.json) · [Independent checks](test_packet.py) · [Local receiver evidence](../NOTE.md)

This is a controlled thin-row limit with a prepared population of [persistent cold receivers](../NOTE.md#the-observer-comparison). The calculations concern simulated means and their derivatives. The propagation uses the field recurrence with no geometric optics premise. The result is separate from the [finite flight with renewed pairs](../../dynamic/pilot/NOTE.md).

## Who compares what

Use the same matched source A, inventory, sign of the work change, exposure rate $\epsilon$, regular chart, c5 reference and c3 comparison counts as in the [local derivation](../LIMIT.md). A is at the origin. Place cold receivers along $y=0$ at horizontal face spacings of one pitch. The probability per face of placing one receiver is $\rho$, with uniform orientation. Each begins in its lowest isolated component mode. Beginning at the common late opening, keep every incident exchange at constant positive exposure $g$ per comparison. No receiver is replaced. The unknown physical value of $\rho$ matters.

The transmitter prepares a pilot travelling in the positive $y$ direction, uniform in $x$ over the detectors' finite past cones. Use [two signed loop preparations](../../dynamic/NOTE.md#set-the-pair-with-one-incident-frequency) to specify the two incoming records of this free field locally. Use separate copies for its two real quadratures. A row just upstream records the incident wave. Two downstream observers B and C record $-B_{\rm field}=C_{\rm face}^{\top}U$ at $x=R,\beta R$, respectively, with $\beta=5/4$. Take $R$ a multiple of four. For example use rows tending to $gy=-1,+1$ for the upstream and downstream readings as $g$ decreases. Subtract the unilluminated trials and calibrate the free propagation to both observers. Compare the higher source work with the same-address mixture. The initial source work difference is 0.686764646. A change in an isolated receiver's exchange phase alone earns no time shift here.

Use the same scaled profile every time. Write $t=g n$ in terms of that observer's comparison count $n$, and subtract the free arrival time. The signed incident trace is proportional to
$$
 m(t)=\int w(\nu)e^{-i\nu t}\,d\nu,\qquad
 w(\nu)=\left[1-\left(\frac{\nu-\nu_0}{d}\right)^2\right]_+^5 .
$$
The first band has $(\nu_0,d)=(0.10,0.04)$ and the held band $(0.17,0.055)$. Every component lies below the nearest active line $0.34338$. Its frequency in comparison units is $g\nu$. The signed magnetic amplitude can be scaled by $g$ before taking the pilot derivative to keep the integrated electric amplitude bounded.

## What survives passage

Write $\delta$ for the high-minus-reference derivative in $\epsilon$ and placement probability $\rho$ at zero, on the linear pilot reading. The [row solution](LIMIT.md) gives an in-band correction relative to free transmission at $x$ of $i\nu A(\nu)/x$, to leading order, where
$$
 A(\nu)=\frac{\sqrt2\,4^2\eta}{48\kappa}\,C(\nu).
$$
Here $C(\nu)$ is the [two-line change of susceptibility](../NOTE.md#the-second-line-matters), $\eta=0.00146904855$ and $\kappa=18$. The leading correction disperses the packet. The proof retains the possible coherence changes of the unaveraged receiver. The two detectors reject their shifted frequencies in the stated limit. No average over pilot launch times is required.

Let brackets average against $|w|^2$ normalized to one. B takes $\sum n|m_n|^2/\sum|m_n|^2$ for the received trace, with the same time window on both arms. For a small tilt $\theta$ toward positive $x$, C relative to B gains $i\nu g(\beta-1)R\theta/c$ times the free trace. Project the difference of the two received traces on this calibrated template, with $c=1/\sqrt6$ pitches per comparison. This is a two-station estimate of the horizontal wave normal, averaged over their baseline. The limiting coefficients are
$$
 gR\,\delta n_{\rm arrival}
 \longrightarrow \langle A+\nu A'\rangle,
 \qquad
 g R^2\delta\theta
 \longrightarrow -\frac{c}{\beta}
 \frac{\langle\nu^2 A\rangle}{\langle\nu^2\rangle}.
$$
The first identity follows by differentiating the intensity centroid, or by the Fourier time-moment identity. The second is the phase difference divided by the known angular calibration. A negative angle points toward A. The $1/\beta$ comes from a finite secant of inverse range. Letting $\beta$ decrease to one after the other limits gives the local gradient.

| Band centre | Scaled arrival change | Scaled angle in radians | Scaled mean phase divided by frequency |
|---:|---:|---:|---:|
| 0.10 | $+8.47345\times10^{-5}$ | $-2.29015\times10^{-5}$ | $6.99177\times10^{-5}$ |
| 0.17 | $+1.50724\times10^{-4}$ | $-2.85801\times10^{-5}$ | $8.69344\times10^{-5}$ |

The last column is $\langle A\rangle$. In particular it cannot replace the arrival detector. For the first band the leading time change in **field comparisons** is $8.47345\times10^{-5}\rho\epsilon/(gR)$. This records an optical delay on the paired field hand. It gives no independent change in the tick rate of a material clock or conversion to laboratory seconds.

## Calibration and controls

* The [replay](packet.py) synthesizes both quadratures of the incident and in-band outgoing changes. A separate [retarded integral](causal.py) starts the projected receiver at $t=-1200$ and acts to $t=1200$, with no stationary projection. The two estimators agree with the spectral integrals within $10^{-12}$ in the scaled coefficients. Adding a test imaginary antisymmetric input changes the outgoing trace substantially and leaves both comparisons within that tolerance. These are numerical checks of the limiting calculation.
* A uniform constant phase produces zero centroid delay. A calibrated time shift and a tilt are recovered separately. Replacing the 90-word receivers by cold two-order pairs reverses both signs on both bands. With no placements there is no additional signal.
* At zero source drive the same cold row has the isolated susceptibility $\Pi_0=2a X/(X^2-\nu^2)$ from its low-to-middle line. In the isolated row phase formula replace $\eta C$ by $4\Pi_0$ and omit $1/x$. The factor four comes from averaging one directional projection instead of two. The corresponding first-band delay is $0.03228594\,\rho/g$ comparisons to first order. Thus the source-induced arrival change divided by that independently measured row delay is $0.00262450\,\epsilon/R$ in this band. The held band predicts $0.00452293\,\epsilon/R$. This calibration removes the common dilution and rate scale at linear order. It assumes that the same material, orientation distribution, band in exchange units and occupancy remain in place.
* A row with the same local response at both stations contributes no tilt. If placements at C are $\beta$ times as likely as at B, their larger weight cancels the inverse-range change. Greater coverage can reverse the tilt. Each station therefore needs its own blank calibration or a separate derivation of the common population.

These comparisons establish transmission by this prepared instrument in the [iterated limit](LIMIT.md). They do not establish that ordinary exterior matter realizes this population, that its optical response is independent of material, or that the exposure calendar is proper time. No finite-rate or sampling tolerance follows.

Run from RER with NumPy, SciPy and SymPy available.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.medium.autonomous.flight
python3 -B -m "$m.packet" --verify
python3 -B -m pytest -q -p no:cacheprovider -W error "${m//.//}"
~~~
