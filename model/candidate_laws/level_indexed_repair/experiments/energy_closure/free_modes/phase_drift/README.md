# A long-wave clock predicts a travelling packet’s motion

Ada and Bea can use two standing-wave frequencies and a one-bin phase comparison to predict a different experiment. In chamber units, a moving packet was predicted to travel between **−3.117688 and −3.117683** in its first dwell. The independent position meter read **−3.117688 to −3.117679**. After a half-strength grating the packet stopped to the resolution of the meters. A full grating reversed the displacement. The same long-wave experiment also resolves the discrepancy of an exact massive dispersion at a wavelength of **64 bins**, about **0.30–0.34 parts per million** of the 1.23271 frequency relative to the mounted clock zero. The absolute discrepancy of 0.0000003712–0.0000004071 chamber units is independent of a common offset. [Observer notebooks](books.json.gz) · [Interval reader](read.py) · [Independent position experiment](../../../particle_identification/energy/rest_pair/isotope/spatial/differential_recoil/free_coast/README.md)

## Timing four long waves (2a)

Use the four lowest-frequency preparations of the [earlier free-box experiment](../README.md). There are 32, 64, 96 and 128 half-waves between the walls. Each is selected by pumping one spatial bin. The independent spatial analyzer tests all 4,095 standing gratings. The earlier mixed preparation gave only half the power on its strongest grating. All four science packets saturate the 23-bit purity meter on both acquisitions.

Switch off the pump and binding during observation. Use the earlier short-time phase reading to choose a nearby reference on a grid of 1/1,024 chamber frequency units. Recombine each surviving packet with a copy advancing at that reference after 64 and 256 chamber dwells. Both quadratures are transmitted to each observer on complete Level 4 and bounded Level 202. The earlier intervals put the residual angle within one radian throughout the longer dwell. This fixes the phase branch independently of the new reading. The integer reader bounds the inverse sine, half-count rounding, phase error from every unresolved spatial mode and a numerical allowance of two billionths on the quadrature. Both dwell intervals agree. The dwell standard and phase reference belong to the commissioned chamber. Ada’s and Bea’s own receipt counts date their reports.

Any exact positive-frequency massive dispersion on this uniform ruler has $(b+y)^2=A+B n^2$, with the frequency zero $b$, rest scale and speed all free. Three readings constrain these quantities. The fourth tests them. For the hopping comparison, two frequencies calibrate the offset and scale of $1-\cos(n\pi/4096)$.

| Evolution and calibration | Predicted fourth frequency | Read fourth frequency |
| --- | ---: | ---: |
| Free chamber, massive fit to first three | 1.2327103440–1.2327103785 | 1.2327099713–1.2327099729 |
| Free chamber, hopping shape from first and third | 1.2327099683–1.2327099752 | 1.2327099713–1.2327099729 |
| Massive positive control, same clock procedure | 1.2289937077–1.2289937423 | 1.2289937241–1.2289937256 |

The older short-dwell measurement admitted a massive fit to all four long waves. The longer observation distinguishes them at this finite wavelength. An effective approximation at coarser precision or at longer wavelengths remains possible.

## Using the two frequencies to predict motion (2a)

The first and third standing waves independently give a hopping scale $K$ between 255.9999993 and 256.0000006. In the [recoil experiment](../../../particle_identification/energy/rest_pair/isotope/spatial/differential_recoil/free_coast/README.md) the launch occupied a 63-bin envelope. Keep its hard walls, free generator, unit dwell and prepared grating. Interfere a copy of the packet with a copy shifted by one spatial bin. The two complementary port probabilities are $\|\psi\pm i S\psi\|^2/4$ for a right shift $S$ with zero extension. Their difference reads $J=\operatorname{Im}\sum_j\bar\psi_j\psi_{j+1}$. The two output ports exchange their readings under a full kick.

For the nearest-neighbour chamber, the position commutator gives $d\langle x\rangle/dt=KhJ$ at spacing $h=1/16$. The independent [wall control and launch aperture](../../../particle_identification/energy/rest_pair/isotope/spatial/differential_recoil/free_coast/WALL.md) bound the velocity drift in one interior dwell by $10^{-10}$. Read the phase ports at the start of each coast and predict its displacement. Then open the earlier position notebooks. The position meter and its readout play no part in setting $K$ or $J$.

| Held coast | Predicted displacement | Measured displacement |
| --- | ---: | ---: |
| Before the grating | −3.117688 to −3.117683 | −3.117688 to −3.117679 |
| Closed grating | −3.117688 to −3.117683 | −3.117692 to −3.117683 |
| Half grating | −0.0000039 to +0.0000001 | −0.0000039 to +0.0000039 |
| Full grating | +3.117683 to +3.117688 | +3.117679 to +3.117688 |

The recoil team used these standing-wave readings with its own one-bin launch and grating measurements to [predict two packets’ finite-impulse inertias](../../../particle_identification/energy/rest_pair/isotope/spatial/differential_recoil/free_coast/two_packets/README.md#a-wave-clock-predicts-both-inertias-independently). Both predictions fit their respective measurements using one kinetic coefficient.

**Scope for OW-30.** The time and phase measurements predict spatial motion of a localized packet on the same mounted kinetic operator. The finite-spaced operator also gives a measurable correction to massive dispersion. The reference repair transmits the observations. Showing which freely repaired excitation carries a comparable phase, and on which independently measured clock and range, remains open. These comparisons also calibrate the chamber interpretation of the OW-02 recoil experiment.

Run `python3 -IBS read.py` to check the exact notebook intervals. Run `python -IB acquire.py` with the reference dependencies to reacquire both levels. [Protocol](PLAN.md) · [Native acquisition and instruments](acquire.py)
