# One moment from two observer comparisons

**OW-05 · Conditional.** Ada prepares a localized, polarized electron at rest. With her probe drive off, Bea compares the static readings around Ada for opposite polarizations. In a second preparation Ada puts the same species in a weak, uniform field and times the precession of a transverse spin on her own calibrated clock. The following implication predicts both readings with one moment. No internal orbit is required.

### What fixes the moment

Use independently established charge \(q\), mass \(m>0\), action unit \(\hbar\) and spatial spin \(S_i=\hbar\sigma_i/2\). The kinetic premise is \(H=(\boldsymbol\sigma\cdot\boldsymbol\Pi)^2/(2m)\), with independently identified kinetic momenta. Their commutators in the observed orbital sector give \(i\hbar q\,\epsilon_{ijk}B_k\) in the same field calibration as the probes. The reference experiment must bound leakage from this sector and other spin-dependent work. The finite Pauli square then gives the spin energy \(-q\,\mathbf S\cdot\mathbf B/m\). Comparing its moment with \(gq\mathbf S/(2m)\) gives \(g=2\) at this order. The two levels in a uniform field have gap \(\hbar |qB|/m\). Coherent evolution with that energy generator gives Larmor angular frequency \(|qB|/m\), and reversing the field reverses the phase advance. [Pauli square](../../../../Lean/EventAlgebra/PauliMinimalCoupling.lean#L169) · [Spatial spin premise](ROTATIONS.md) · [Gap and finite pickup identity](MagneticProbe.lean)

The uniform-field commutator is a statement about matrix elements in the tested sector. The trace of an exact commutator on an entire finite space vanishes. One can use the full square first, then compare its compressed matrix elements on the occupied sector, including contributions through other levels. The phase comparison also needs a calibrated energy-to-clock relation. A bound \(\epsilon_H\) on the two-level Hamiltonian error gives a gap error at most \(2\epsilon_H\). An anomalous moment or other correction must fit the precision claimed for \(g\simeq2\).

### What makes the resting electron a source

Model the weak static response of a finite set of calibrated instruments by coordinates \(a\). A map \(C\) gives the three field components at Ada. Bea's pickup has reading \(d^Ta\) per chosen probe normalization, and its driver has setting \(I\). Suppose source and probe exchange **the same reversible work**, described to the required precision by

\[
E(a)=\tfrac12a^TLa-\boldsymbol\mu^T C a-I\,d^T a,
\qquad \boldsymbol\mu=(q/m)\langle\mathbf S\rangle .
\]

Here \(L\) is symmetric and positive definite on the measured modes after any redundancy is removed. Its response and the probe normalization can be calibrated with Ada's electron absent. The particle term is the spin energy derived above, applied to these same modes. The linear response must hold with the localized source present, including bounds on spin-dependent orbital currents and probe loading. Comparing reference sources and exchanging driver and receiver can test the work law; deriving it directly from repair also suffices.

Stationarity gives \(La=C^T\boldsymbol\mu+I d\). With \(I=0\), half the difference of Bea's readings for opposite stationary spins is \(\boldsymbol\mu^T C L^{-1}d\). The vector \(C L^{-1}d\) is independently obtainable by driving Bea's probe at unit strength with the particle absent. This determines the passive reading without using it to fit the moment. A device that applies a field to Ada's spin but has no reciprocal coupling back to Bea gives the same Larmor frequency and zero passive signal.

To infer a **spatial dipole**, independently calibrate small oriented probes at measured separations outside the source. For a unit test dipole of orientation \(n\), the magnetic transfer vector on that domain must agree within its errors with \(k[3\hat r(\hat r\cdot n)-n]/r^3\), with \(k\) fixed by reference sources. At equal radius with probe axes parallel to Ada's spin, axial and equatorial pickups then have ratio \(2:-1\); doubling the radius divides either reading by eight in the dipole regime. This calibration concerns the apparatus and the region. The held prediction concerns the electron. Finite source and coil sizes, boundary effects and uncertainty in the oriented transfer must be carried through. A transfer-vector error at most \(\epsilon_b\) contributes at most \(|\boldsymbol\mu|\epsilon_b\) to that pickup; uncertainty in the moment, spin-odd backgrounds and receiver noise enter separately.

### Standing on level-indexed repair

The installed cell supplies reversible internal port responses. Spatial spin on an identified resting charge, the kinetic commutators and phase clock, and reciprocal work with a calibrated magnetic probe remain open together. No existing moment or passive pickup was used to set them. Establishing these premises on the same preparation would settle the row on their domain. [Reference cell](../PORTS.md) · [Orbital-turn control on the repair](../experiments/particle_identification/matter/spin/turn_aperture/README.md)
