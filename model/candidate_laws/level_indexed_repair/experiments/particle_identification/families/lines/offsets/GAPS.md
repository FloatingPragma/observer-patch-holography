# Which electron–muon phase gap could this chamber resolve?

**If a sharp line at each of the electron, muon and tau masses supplied at least 1% of the detected spectral weight, the electron–muon phase advance at one chamber dwell could not lie between 0.00006008 and 119.37950 radians.** This excludes the entire open interval under a common affine conversion from mass to phase advance. The conversion scale has yet to be measured on a charged excitation in this law. Its common energy zero cancels from the result. Very small scales and full-turn aliases remain compatible with the two readings. [Station 2603’s quadrature records](../../../energy/flight/README.md#a-bound-from-both-phase-quadratures) · [Reproducible bounds](gaps.py)

### How two dwell settings constrain the gaps

Assume the same positive spectral population and phase calibration at both settings. Allow other detected energies. Write \(E_i=b+\alpha m_i\) for the phase advance in radians per chamber dwell for family \(i\), and \(x=|\alpha|(m_\mu-m_e)\). At dwell \(t\), the normalized phasors \(z_i=e^{itE_i}\) have mean \(A(t)\). Put \(u=A(t)/|A(t)|\). Their mean squared distance from \(u\) is \(2(1-|A(t)|)\). Cauchy–Schwarz therefore bounds each squared pair chord by

\[
 |z_i-z_j|^2 \le (1/w_i+1/w_j)\,2(1-|A(t)|).
\]

Here \(w_i\) is the weight of a single frequency in the total normalized detector signal. A 1% production fraction or a 1% integral over a broad feature does not bound its centre by this inequality. Applying it to the unstable muon and tau requires either the sharp-line approximation with a quantified error on both dwells, or an independent line-shape and width calibration whose errors are propagated before bounding the mass gaps.

With \(w_i,w_j\ge0.01\) and half a code of uncertainty on each measured quadrature, the angular distances between the two phases are below 0.00644741 radians at dwell 4 and 0.00507446 at dwell 5. Hence \(4(E_i-E_j)\) and \(5(E_i-E_j)\) are close to \(2\pi k\) and \(2\pi l\). Five times the first error plus four times the second is less than one turn. The integer \(5k-4l\) must vanish. Every one-dwell gap is consequently within **0.001014892 radians** of an integer number of full turns.

For the mass ratio \(r=(m_\tau-m_e)/(m_\mu-m_e)\), the independently quoted one-uncertainty intervals give \(16.8937069<r<16.8954196\). In MeV the adopted central values are 0.51099895000, 105.6583755 and 1776.93, with half-widths 0.00000000015, 0.0000023 and 0.09. The calculation ranges independently over this rectangle. It does not assign a joint confidence level. Requiring *both* \(x\) and \(rx\) to lie in their allowed full-turn windows gives the exclusion above without any upper energy bound. [Mass intervals used by the family comparison](../../flags/aliases.py) · [Particle Data Group lepton summary](https://pdg.lbl.gov/2025/tables/rpp2025-sum-leptons.pdf)

| Additional bandwidth premise | Remaining possibilities from these two settings |
|---|---|
| Individual phase energies satisfy \(\lvert E_i\rvert\le1024\) | \(0\le x<0.00006008\) or \(119.37950<x<119.38154\). These intervals are outer bounds. |
| All three sectors are scalar shifts of the original radial operator and each full operator has norm below 1024 | Only \(0\le x<0.00006008\) remains. |

For the point-energy bound the second window is real. Set \(x=38\pi\) and \(r=321/19\), which gives \(m_\tau=1776.9482554\) MeV at the central electron and muon masses. Take the original chamber energy plus −160, −141 and +161 full turns. Each energy lies in [−1024,1024]. Both complex readings are identical to the original at both integer dwells for any normalized mixture of these three energies. A separate example at \(x=10^{-8}\) radians with three equal populations also reproduces all four rounded coordinates. These examples test the two measured dwell settings.

For shifted copies of the **full** chamber, two neighboring radial bins have a hopping entry of −128. Their equal and opposite superpositions have expectation values separated by 256. The complete operator therefore has bandwidth at least 256. Including the shifts requires a total width at least \(256+rx\), whereas the norm bound permits less than 2048. The 321-turn span exceeds 2016, excluding that window under the full-operator premise. This constraint comes from the mounted radial apparatus. Inferring a lepton spectrum would require measuring the mass-to-phase conversion, each line's coupling and the shared excitation in an independent rest measurement. [Original radial operator](../../../energy/meter.py) · [Registered norm bound](../../../../energy_closure/README.md#finite-holds-and-error-bounds)

### A clock setting that separates electron and muon responses

In a rest-frame measurement of this complex amplitude, an independently calibrated dwell of \(h/[2(m_\mu-m_e)c^2]\), about **1.96661 × 10⁻²³ s**, puts the two central phases half a turn apart. If both sharp lines supply at least 1% of the normalized signal, equal portions of their contributions cancel. Even with arbitrary other lines, 1% dwell error and the quoted mass errors, the total amplitude is **at most 0.980315**. This uses both measured quadratures and is independent of the absolute energy zero. A repeat with that exposure and established line coupling would distinguish a nearly unit-amplitude response. The recorded chamber dwells have no such calibration in seconds. For comparison, assigning one Planck time to one dwell would give an electron–muon phase difference of only **8.61 × 10⁻²¹ radians** per dwell. Equating an observer receipt to a Planck time would still require measuring the number of such intervals in the chamber exposure. [Clock and energy units](../../../joint/scale.py) · [NIST constants](https://physics.nist.gov/cuu/pdf/RevModPhys.97.025002.pdf#page=45)

Run `python3 -IBS gaps.py` here. It decodes the paid reference frames, verifies the angular inequalities and integer windows with rational arithmetic, and checks the two compatible examples against the archived codes.
