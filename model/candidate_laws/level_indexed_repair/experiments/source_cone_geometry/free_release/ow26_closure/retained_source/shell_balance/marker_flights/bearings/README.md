# Could two observers rule out equal clock rates using only bearings and areas?

Suppose B and C identify the same freely propagating, nonradial light ray at two stationary, independently surveyed round shells. Each records its angle α to the local radial direction. If the shell areas are \(A_B\) and \(A_C\), their relative proper clock rate obeys

$$
\frac{N_C^2}{N_B^2}=\frac{A_C\sin^2\alpha_C}{A_B\sin^2\alpha_B}.
$$

The observers can therefore decide this comparison with an area **ratio** and calibrated angles. They need neither a time of flight nor synchronized clocks. The result follows because the conserved angular momentum divided by conserved energy on one ray equals \(r\sin\alpha/N\), where \(A=4\pi r^2\). The time normalization cancels. This assumes vacuum light propagation in a smooth static, spherically symmetric effective geometry, stationary receivers, and a common source centre. [OPH optical derivation](../../../../../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L3491) · [Perlick's exact lens equation](https://doi.org/10.1103/PhysRevD.69.064017)

**A decisive reading.** Let C be farther out. A lower bound on \(A_C\sin^2\alpha_C\) strictly above the upper bound on \(A_B\sin^2\alpha_B\) forces C's clock to run faster. A second ray must return the same ratio with its own pair of bearings. The two cross-products of squared sines must agree even before the common area ratio is known. [Finite sign and two-ray checks](ShellBearings.lean) If observers can independently register a tangent passage at B, the denominator reduces to \(A_B\). In a differentiable static reconstruction this positive clock difference also forces inward initial acceleration at *some* radius between the shells, since a probe released from rest has inward areal acceleration \(a=f\,d\log N/dr\), with \(f>0\). Identifying that radius or proving an inverse-square profile requires more information. [Release identity](../../../../../BALANCES.md)

### Which bearings do the actual landmarks resolve?

We read the two [archived Level 202 listener preparations](../README.md). A single admitted unit runs under ordinary settlement. W records the departure and next return on its own book. B and C identify the local incoming doors and count their own receipts. At these survey cuts the three local replenishment prices already agree. This tests the optical reader on a different preparation from the retained-source echo at 20. The table includes **every** completed excursion that actually visits a landmark. The port sequences repeat on the unmarked and swapped-mark copies. The far listener had returns on 13 of 24 admissions and none visited either landmark. A landmark mark left over from an earlier trip does not qualify.

| Near admission | W's receipt interval | Incoming doors along this excursion |
|---|---|---|
| 2 | 7 to 8 | B2, B1 |
| 6 | 13 to 14 | B1, C0, C1, C2, B0 |
| 16 | 26 to 27 | B1, B2, C0, C2, B0 |

Suppose each door has a fixed transverse sine at that landmark and each landmark retains the same optical radius across these trials. For one free ray, every door on one line of the table must give the same optical impact parameter. Admission 2 ties B2 to B1. Admission 6 ties B1 to all three C doors and B0. This accounts for all six doors before checking admission 16. That last excursion obeys the equality but supplies no independent angular contrast. The [reader](read.py) constructs unit-rate and unequal-rate examples satisfying all these sine equations. It makes no geodesic fit to the whole routes.

The full directions give a stronger control. At a fixed spatial point of nonzero radius, one smooth ray in a static spherical geometry has at most **two** incident directions in a fixed local frame. Its conserved angular momentum fixes its orbital plane and oriented tangential velocity there. Only the radial sign can switch. A radial ray also has only the two radial directions. Admission 6 enters C on all three doors on one excursion; admission 16 does the same at B. If those doors registered three distinguishable incident directions, either excursion would rule out its interpretation as a single free ray for **both** candidate clock profiles. The records certify door identity. An independent angular calibration and ray-identity control are still needed to use the area–bearing test on this source. The [earlier orbit test](../../../../../natural_probe/README.md) used the names of subsequent receivers on a different preparation.

Replay with `python3 -ISB read.py` here. The parent [native replay](../radar.py) checks the two collars. [Registered question](PLAN.md)
