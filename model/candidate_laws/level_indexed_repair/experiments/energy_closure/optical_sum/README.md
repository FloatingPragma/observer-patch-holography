# Two calibration readings predict a signed optical sum

Ada and Bea used earlier grating-work measurements and **two unresolved optical readings** to forecast the separate s and d responses of the mounted radial chamber. On its lowest p preparation the signed total was about **+0.500**. Reversing the signs on alternating bins left the initial radial density exactly the same and changed the measured total to **−0.100**. All six held intervals lie inside their forecasts. [Plan](PLAN.md) · [Readings and local clock dates](readings.json) · [Paid books](books.json)

## 2a · What the observers read

Each setting reports the initial slope of a signed optical quadrature in chamber units. The reader first opens the old q=8 work books and the summed response from two calibrations on adjacent bins. It uses neither channel separately in calibration. The six held responses are reported below with bounds rounded outward.

| Preparation | Reading | Forecast | Measured |
|---|---|---:|---:|
| Bound p | s | −0.16827 to −0.16509 | −0.16769 to −0.16567 |
| Bound p | d | 0.66242 to 0.67094 | 0.66563 to 0.66765 |
| Bound p | sum | 0.49415 to 0.50584 | 0.49894 to 0.50096 |
| Alternating sign | s | −0.50462 to −0.49540 | −0.50098 to −0.49896 |
| Alternating sign | d | 0.39744 to 0.40260 | 0.39901 to 0.40104 |
| Alternating sign | sum | −0.10717 to −0.09280 | −0.10095 to −0.09893 |

Raising only the d output Hamiltonian by 1/16 left both s readings unchanged and broke the original d and total forecasts. A separate zero-dwell radial-strength measurement gave $K=\langle r^2\rangle$ between 29.99281 and 29.99285 on all four held arms. Including the predicted d shift from that measured strength puts the observed d readings and totals back inside their intervals. The new totals were **0.99882 to 1.00084** and **0.39892 to 0.40094**. The summed quadrature goes through the converter before rounding, so its code is read separately from the two resolved codes. The three readings use the same underlying mounted evolution.

## Why the forecast works

Let $C=\sum_i\mathrm{Re}(\overline\psi_i\psi_{i+1})$. For the supplied nearest-neighbour kinetic operator, the symmetric work at one grating setting is proportional to $C$. The adjacent in-phase pair has $C=1/2$. The two archived works therefore give $C=W_{\rm bound}/(2W_{\rm pair})$. The pair's diagonal centrifugal potential can differ because it commutes with the grating. The sign-staggered input has $-C$. [Earlier independently dated work](../README.md) · [Commissioning records](../../../openwave/chamber/books.json)

In channel $l$, the signed quadrature is $-a_l^2\,\mathrm{Im}\langle r e^{-itH_p}\psi,e^{-itH_l}r\psi\rangle$, where $a_l$ is the installed dipole angular amplitude. Its slope is $a_l^2(\langle r\psi,H_l r\psi\rangle-\mathrm{Re}\langle rH_p\psi,r\psi\rangle)$. For the common potential the diagonal terms cancel. On a link, with step $h=1/16$ and hopping $-1/(2h^2)$, the surviving kinetic factor is the hopping times $-(r_{i+1}-r_i)^2$, giving $C/2$ after summation. The centrifugal difference supplies $-1$ in s and $+2$ in d. Thus the slopes are $u(C-2)$ and $v(C+4)$, with $u=a_s^2/2$ and $v=a_d^2/2$. The detuning adds $2vK/16$ to d.

The unresolved calibrations on the in-phase and opposite-sign adjacent pairs give $B_+$ and $B_-$ at $C=+1/2$ and $-1/2$. Put $X=B_+-B_-$ and $Y=(B_++B_-)/2$. Then $u=(4X-Y)/6$ and $v=(2X+Y)/6$. The decoded bounds are **0.16516 to 0.16819** and **0.13249 to 0.13418**. In the stationary bound preparation the signed sum has an energy-weighted transition interpretation, including downward contributions. The staggered run measures the initial two-evolution slope of a nonstationary preparation.

### A comparison that also holds with an unknown diagonal shift

Consider the total reading on the bound input minus the reading after sign reversal. The initial bin populations are identical. Any fixed, real diagonal shift in either output channel contributes the same weighted sum of those populations to both slopes, so it cancels. The difference is $2C(B_+-B_-)$ even if the shift varies from bin to bin. This deduction uses the same input vectors, hoppings, dipole and dwell calibration for the two exposures. A change in an output hopping or in the phase reference can affect it.

The original work and unresolved calibration predict **0.59568 to 0.60428** for this difference. The original output gave **0.59787 to 0.60191** and the detuned output gave **0.59788 to 0.60192**. These intervals use no measurement of the detuning or radial strength. The detuned absolute total falls outside its earlier forecast in both preparations. The instrument thus distinguishes the binding-sensitive absolute reading from a difference whose dependence on output diagonal shifts cancels.

## Resolution and scope

The acquisition propagates the radial inputs and evaluates the complex overlaps before encoding each report. At four positive dwells $k\tau$, with $\tau=1/32768$, the reader uses weights $(8/5,-2/5,8/105,-1/140)/\tau$. The quadrature is odd for the real matrices and real inputs. These weights extract the linear term and cancel degrees 3, 5 and 7. A common energy shift of 512 cancels out of the overlap. Each shifted Hamiltonian has norm below 1024 by its row sums. The installed angular normalization supplies $\sum_l a_l^2\leq1$ before calibration. With $r<256$, the product derivative of order nine is bounded by $256^2(2\cdot1024)^9$. Taylor's remainder gives a slope error below 0.000309. The reader includes signed 24-bit rounding at gain $2^{31}$ and a $10^{-8}$ numerical allowance per quadrature. The resulting slope bound is 0.001007. A separate 18th-order propagator checks each numerical evolution in double precision. The per-quadrature allowance is a numerical assumption. The recorded codes reproduce in the tested environment. [Acquisition](native.py) · [Cold decoder and error bounds](readout.py)

The radial p Hamiltonian, s and d output generators, dipole coupling, phase reference, grating, laboratory dwells and electronic gains are mounted apparatus. On the bounded Level 202 carrier, Ada (0) and Bea (5) receive the same values in their own paid books. Their first complete report is at credits 5,077 and 11,154, respectively. The final held report is at 27,253 and 55,218. The calibration uses 164,614 transfers and each held arm uses 247,414. This tests a common work and optical response of the prepared chamber. A free excitation's rest energy, an emergent dipole coupling and a native optical absorber still require independent evidence.

Run `python3 -IBS readout.py` to reproduce the forecasts from the books with the standard library. Run `python3 -IB native.py` for the full radial propagation and native carrier replay.
