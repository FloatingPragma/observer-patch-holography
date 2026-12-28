# Can the light from a vanished pair make the same charges again?

A held test links three reactions on the same operational classes: tag the annihilation line, scatter it on a separately prepared charge at rest, then collide that scattered light with a second ray. Changing only the scattering angle from **60° to 120°** changes the final two-charge channel from kinematically open to forbidden on the equal-mass hypothesis. Its frequencies, bearings and outgoing tracks can be compared without assigning seconds to a Level 202 receipt. The comparison assumes calibrated radiation with \(E=h\nu\), null four-momentum and conservation in a shared inertial frame. [Recoil implication](../Recoil.lean) · [Two-photon pair threshold](https://doi.org/10.1103/PhysRevAccelBeams.26.054601)

### Measure the line and reserve two settings

1. Prepare two independently identified conjugate charges of equal rest energy \(m\), free and at rest with negligible relative and total motion. Match their encounter to exactly two independently resolved radiation quanta. In that frame momentum balance makes the rays opposite and equal in energy. The closed energy ledger gives each line quantum \(E_0=h\nu_0=m\). Tag both incoming charges, count the outgoing radiation and bound any residual apparatus work, escaping radiation or surviving input. Opposite signed receipts cancelling at a reunion allow ordinary transport. Even opposite equal calorimeter clusters can conceal a collinear third ray. [Disappearance and angular controls](../../../../openwave/annihilation/README.md) · [Missing-product alternatives](../../../../openwave/DAUGHTER.md)
2. Send either enrolled line ray to a free target at rest in this frame with unchanged final mass \(M\). Tag the target recoil and outgoing ray at the same vertex. Write \(r=\nu'/\nu_0\), \(\kappa=E_0/M\), and \(\theta\) for the photon deflection. The target mass shell gives \(M(E_0-E')=E_0 E'(1-\cos\theta)\), hence \(r=[1+\kappa(1-\cos\theta)]^{-1}\). In the same-mass test \(\kappa=1\), so \(r=1/(2-\cos\theta)\). A calibration near 90° gives \(\kappa=(1/r-1)/(1-\cos\theta)\) independently of the two held settings. A target with \(M=2m\) gives \(r=2/3\) at 90°, instead of \(1/2\). [Existing two-track calibration](../BEARINGS.md)
3. Scatter fresh line quanta at the two held settings. Intersect each outgoing ray with an independently frequency-calibrated ray at \(y=\nu_2/\nu_0=2\). Keep the target, second beam and collision geometry fixed. At crossing angle \(\psi\) the squared pair invariant in units of the threshold for two charges of the target mass is

\[
 X=\frac{s}{4M^2}=\frac{\kappa^2 r y}{2}(1-\cos\psi).
\]

For a head-on crossing and the ideal free equal-mass line the predictions are

| Held scatter angle | Outgoing frequency fraction \(r\) | \(X\) | Prediction for a closed two-charge event |
|---|---|---|---|
| 60° | 2/3 | 4/3 | Allowed. Each outgoing charge has speed \(c\sqrt{1-1/X}=c/2\) in the reconstructed pair frame |
| 120° | 2/5 | 4/5 | Forbidden for two charges of rest energy \(M\) |

The two original back-to-back photons fly apart. Fresh beams or calibrated steering are needed for collisions. Reserve matched trials for destructive line and frequency measurements. On a collision trial, associate the continuing radiation with its partner photon and the scattering recoil without absorbing it upstream. Two unshifted line photons aimed head-on are exactly at threshold, with zero relative final momentum. Using the second frequency above gives a finite margin on both sides. Any observed pair needs independent charge and mass identification, a common vertex, beam-off and target-background controls, and energy–momentum closure including steering or material recoil. Kinematics gives no minimum event rate in the allowed arm. Interpreting an empty sample there requires a production model, flux and acceptance.

### Error and competing explanations

As an example, let the near-right-angle calibration give \(0.495\le r\le0.505\) and \(-0.01\le\cos\theta\le0.01\). Then \(9900/10201\le\kappa\le10100/9801\). Allow an error of 0.01 in each held scattering cosine, \(1.98\le y\le2.02\), and \(-1\le\cos\psi\le-0.98\). Outward interval propagation gives **\(X_{60}>1.19\)** and **\(X_{120}<0.89\)**. These illustrative bounds require simultaneous coverage of the input errors, including line width and clock transfer. A measured pair in the second arm with those bounds would falsify at least one identification or closure premise. [Exact rational replay](kinematics.py) (`python3 -IBS kinematics.py`)

For an isolated bound pair at rest with binding energy \(B\), the two-photon line is \(m-B/2\). For a free pair at zero total momentum with relative momentum magnitude \(p\), it is \(\sqrt{m^2+p^2}\) in units \(c=1\). A moving pair can give unequal laboratory energies, even for two exact photons. Reconstruct the source invariant from \(2E_1E_2(1-\cos\psi_{12})\) and use a target at rest in the stated scattering frame. A missing recoil or a surviving neutral daughter invalidates the two-body closure. Binding, incoming motion, line boosts and any difference between the inverse pair mass and target mass must enter the uncertainty budget. A common rescaling of all masses and photon energies leaves the ratio test invariant. Naming an electron and positron still requires their independent gauge, spin and rest-mass readings. The prepared native surplus and vacancy do not themselves provide these kinematic measurements.
