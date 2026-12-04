# Can the photon candidate measure expansion?

**Result.** The same Level 202 packet returned the same signed waveform at two launch epochs, on both the logged aperture and a larger rebooked control. Neither offered qualified light flight to a freely comoving source. This tests the instrument, not whether the universe is expanding. The observer-clock formula for the expansion rate is simple once that physical comparison is established.

## What the rate means to the observer

On one local proper clock let $s,r$ be the launch and return of a tagged narrowband packet. Let $q=\nu_{\rm returned}/\nu_{\rm emitted}$ compare its returning and outgoing carrier frequencies on that clock. Suppose the two legs are prompt radial effective light paths, the return preserves the carrier phase, and the same reflector is freely comoving in the reconstructed FLRW description during the measurement. Let $a$ describe the common scale of that congruence. For fixed comoving radius, the optical path gives a constant integral $\int_s^{r(s)} dt/a(t)$. Differentiating with respect to the launch event gives $q=ds/dr=a(s)/a(r)$. So the observer can measure

$$
\overline H_{[s,r]}=-\frac{\log q}{r-s}.
$$

This is the exact average expansion rate over the flight, not local proper acceleration and not a count of newly delivered reports. It equals $H$ on the steady, spatially flat expanding vacuum branch. There the same first echo gives $K=e^{-Hs}-e^{-Hr}$. With that beacon unchanged, a later launch $s'$ predicts $e^{-Hr'}=e^{-Hs'}-K$ and $q'=e^{-H(r'-s')}$. Keep both the later return time and spectral ratio held out. The branch-specific finite implications, a simultaneous interval rule and the held redshift ratio are checked in Lean. [Echo and error theorems](EchoScale.lean) · [Existing repeated-service checks](../comoving_echo/README.md)

Screen capacity gives the prospective **vacuum** rate $H_\Lambda=55.27\,\mathrm{km\,s^{-1}\,Mpc^{-1}}$ after the paper's horizon identification. It does not by itself give today's matter-affected $H_0$, the value of $H$ in a young observer's history, or which beacons form a comoving congruence. With the earlier supplied flat dust-plus-vacuum interpretation and $\Omega_m=0.3153$, the conditional value is $H_0=66.79\,\mathrm{km\,s^{-1}\,Mpc^{-1}}$. Nothing in this detector comparison measures the relevant matter fraction. At the frozen vacuum rate $H_\Lambda t_P=9.65624\times10^{-62}$. Even if a proper echo lasted exactly $24t_P$, its predicted fractional frequency loss would be only $2.32\times10^{-60}$. The calculation is a sensitivity control. It does not equate a field update to a proper Planck tick. [Vacuum and conditional late background](../../../../../../paper/tex_fragments/DISCRETE_SPHERICAL_CAPACITY.tex) · [Conversion controls](echo-scale.json)

## Did the current photon candidate supply that comparison?

**1. Can the apertures carry the low band?** On the current electric-seam release `20261203-electric-seams-v1`, read the authenticated radius-3,000 chart (27 faces) and the radius-7,904 archived camera (188). For the elementary long-wave branch previously qualified by the neutral stencil tests, the face eigenvalue satisfies $\lambda\le 1$. Let $K=C^\mathsf{T}C$ be the oriented face Gram matrix and $B=6I-K$. The maximum row sums of $B^{20}$ on the two archived charts are **830,281,484,412** and **94,827,802,540,385**, respectively. Both are strictly less than $5^{20}=95,367,431,640,625$. Hence every free normal mode has $\lambda>1$ on those charts. This is an integer proof, not an eigenvalue fit. A 396-face rebooked control on the same carrier does admit positive modes below 1. An exact Rayleigh test puts at least one below 0.08162. Every component has a private rim and thus no zero mode. This rules out the previously qualified low band as a free mode on the two tested archived apertures, not on the whole slice, a different aperture, or a future effective reconstruction. [Band receipt and manifests](band-supply.json) · [Original qualified band](../../row_29/README.md#how-close-is-the-screen-field-to-a-transverse-wave)

On those gapped charts the sub-band harmonic comparison is stronger than a power cutoff. For $0<\lambda\le 1$, the resolvent $G=(K-\lambda I)^{-1}$ has a convergent nonnegative walk expansion because $\rho(B)<5\le 6-\lambda$. Omitting a connected target face removes exactly the walks through it. At the source, the reflected harmonic difference is proportional to $-\lambda(G_{ss}^{\rm full}-G_{ss}^{\rm omitted})$ for a real positive proportionality factor. All target returns therefore have the same real sign in that band. Relative harmonic phase delay is zero even when gains vary by range. This is an off-pole particular solution, not a claim that the finite lossless chart settles to it or that a transient cannot arrive.

**2. Send the packet anyway and check the held range and epoch.** Commission a source at face coordinates $(-2,-5)$ on the radius-7,904 camera, from manifest `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Restore the same stock on each of 406 signed windings over the 97-update tone burst. About 92% of the input spectral power is below $1/3$ radian per field update. Compare the source's integrated local signed return when a target at two, four or six face steps is included in the free chart and when it was omitted **before** launch. There are no driven remote replies. The integer recurrence was checked against all face readings of the actual electric updates for the first 24 updates including nonzero source commands. The source readout is a difference of fixed passive preparations, not reflection by a free moving material beacon. [Exact acquisition and scoped receipt](packet_return.py) · [Timing and replay data](packet-return.json)

| Aperture | Causally filtered envelope peaks, all three prepared ranges | Held third predicted from the first two | Identical relative echo samples at each range after a 24-update launch shift |
|---|---|---:|---:|
| Logged 188 faces | 89, 109, 151 | 129 | 168 |
| Rebooked 396 faces | 119, 134, 154 | 149 | 168 |

The causal filter uses only readings through each output appointment. The peak is selected in a fixed window. The table rejects a *single peak-delay ruler on this preparation*. A separate normalized envelope-fit diagnostic hits its search boundary at the far target on both charts and does not resolve a flight time. As a positive instrument control, projecting the free magnetic amplitudes after the drive onto the rebooked chart's normal modes puts about 87% of their squared coefficient norm below $1/3$ radian per update. Producing that band is not the same as measuring flight. An envelope peak is not a frequency ratio $q$. Stationary linear scattering can change peak position and spectral weights without changing a carrier's frequency. The equality across both epochs is exact after aligning the launched tag and persists in the control with both launches in the same free sequence. It establishes no measured expansion in this frozen apparatus. It does not exclude the Level 202 prediction on a different, qualified comoving interface.

**3. Can a moving stock be the reflector?** Not on the sharp fixed-chart interface just tested. The native branch and amplitude are independent of a shared incoming electric shift. On matched stock words a swap adds the same charge difference in both arms. Free curl then transports the packet difference by the same linear map, independent of where such a stock moved. A shutter changes the declared chart from the outset. It does not demonstrate a stock which reflects a packet as it moves. A joint field-dependent interaction or independently emitting free source could supply a different readout. [Same-law incoming-shift test](../../row_29/README.md#is-the-wave-speed-the-limiting-signal-speed)

## How to catch a false positive even with spectral readings

A stationary prompt path of true duration $T$, observed on a clock with $g(u)=-\log(a-bu)/H$ on its finite window, satisfies $e^{-Hg(u)}-e^{-Hg(u+T)}=bT$. That is exactly the comoving flight relation. Frequency is phase per unit clock reading, so $q=g'(u)/g'(u+T)=e^{-H[g(u+T)-g(u)]}$. The same distorted clock therefore reproduces both the timing and the carrier ratio, including three held echoes in the control. This is a mathematical ambiguity, not a claim that the OPH material hand actually runs this way. The local clock must be verified on the physical events and must not be normalized by fitting the desired $H$. Conversely, an affine central clock is not sufficient if a driven reflector is allowed. In flat optics any increasing measured return map $r(s)>s$ can be reproduced with a suitably driven mirror whose reflection event is at time $(s+r)/2$ and radius $c(r-s)/2$. That mirror reproduces $q=1/r'(s)$ as well. Free/comoving motion must be established separately. [Independent positive, flat and warped-clock controls](echo_scale.py) · [Finite implications](EchoScale.lean)

The remaining experiment is a tagged low-band flight in an independently qualified effective light channel to an independently free comoving marker. A free **emitter** with calibrated proper crest intervals can avoid the current passive-reflection problem. A larger copy of the same stationary sharp shutter cannot establish that motion or the clock attachment. This experiment does not close the local gravitational response rows either. Those concern source-dependent proper ranging and clock readings rather than the background expansion rate.

## Replay

From the RER checkout with the electric release mounted:

```sh
p=model.candidate_laws.reciprocal_seam.openwave.row_28.expansion_packet
python3 -B -O -m "$p.band_supply" --verify
python3 -B -O -m "$p.packet_return" --verify
python3 -B -m "$p.echo_scale" > /tmp/ow28-echo-scale.json
cmp /tmp/ow28-echo-scale.json model/candidate_laws/reciprocal_seam/openwave/row_28/expansion_packet/echo-scale.json
(cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam/openwave/row_28/expansion_packet/EchoScale.lean)
```
