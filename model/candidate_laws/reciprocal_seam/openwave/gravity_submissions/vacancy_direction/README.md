# Which way does a vacancy move when the weighed source changes?

On the radius-7,904 slice, observer 254 records a vacancy between two occupied neighbours, 249 and 242. Each neighbour carries one positive charge-third. After six advances of the four enrolled faces, switching the independently weighed chamber changes the signed probability that 249 rather than 242 ends up vacant by **+0.0001972408352**. A second switch with exactly zero energy difference also changes this preference, by **+0.0000161863467**. The directional readout distinguishes electric source preparations that a balance assigns the same mean energy. [Predictions and simulated counts](result.json) · [Source preparation and weighing](../../row_27/tagged_clock_survey/material_scattering/README.md) · [Single-contact calibration](../../row_26/exterior_stock/README.md)

## What the three observers compare

Park other material contacts. Suspend field advances during the bookings. First offer one outer stock a contact with 254's vacancy. Observer 254 measures its load. If it fills, stop. If it stays empty, offer the other contact the same exposure. On fresh copies reverse the order, with equal numbers of both orders. The three owners compare their final loads and identify one vacancy. A matched neutral reference contact calibrates the exposure. The long exposure assumes coherence across 256 counted quarter turns. The number of preceding face advances labels the preparation and carries no unit of proper time. A material implementation would need independently checked exposure and preparation accuracy. [Archived stocks and reciprocal ports](../receiver_ports/three_incident_faces.json)

Let $p$ and $q$ be the first-contact crossing probabilities at 249 and 242 on the same sharp word. An empty reading at 254 restores the original stock and flux word in this sector. The probability triples for a final vacancy at $(249,242,254)$ are
$$
 (p,(1-p)q,(1-p)(1-q)),\qquad ((1-q)p,q,(1-p)(1-q)).
$$
Their mean signed outer count is exactly $p-q$. Counterbalancing cancels the order effect word by word, including for correlated $p$ and $q$. Stopping at the first transfer ensures that the other stock always encounters a vacancy when offered a contact. The booking uses only the load, and all three possible colour labels give the same charge response.

Both donor-to-vacancy ports start at zero flux and traverse their sole active face in opposite senses. Their incident fluxes remain $f$ and $-f$ on all 30 sharp words. In contact action units $t$, the calibrated crossing probability is
$$
 p(f)=\frac{1-\cos(t\sqrt{D(f)})}{2D(f)},\qquad D(f)=1+\big[(1-2f)/18\big]^2 .
$$
There is no directional contrast before propagation. A neutral reference has the same crossing probability on both ports at every flux. For the two specified switches $\Delta\langle f\rangle=0$. With the short-exposure neutral crossing probability $u=\sin^2(t/2)$, the cosine series gives
$$
 \Delta\langle p(f)-p(-f)\rangle =
 -\frac{8}{295245}\Delta\langle f^3\rangle u^3 + O(u^4).
$$
The directional reader detects an odd moment of the incident flux. The single-bond reader detects its second moment at leading order. The finite-exposure results below use the full cosine.

| Received preparation | Weighed switch | Equal-energy switch |
| --- | ---: | ---: |
| Advance 3, one quarter turn | +6.83 × 10⁻¹⁴ | +2.55 × 10⁻¹⁵ |
| Advance 6, 256 quarter turns | +0.00019724084 | +0.00001618635 |
| Advance 8, 256 quarter turns | −0.00000442250 | +0.00000298486 |

At advance six, a seeded multinomial simulation uses $2^{30}$ virtual preparations per order and arm under the ideal calibrated law. The eight raw outcome triples give simultaneous 99% Hoeffding intervals of **[0.00007357, 0.00028486]** on the weighed switch and **[−0.00008064, 0.00013065]** on the equal-energy switch (rounded outward). Only the first sign is resolved by these counts. The second follows from outward interval evaluation of the law. The exposure was chosen in preceding exploratory work. Systematic errors in preparing the arms or timing the exposures would require additional bounds. [Virtual counts and exact rational short-exposure coefficients](result.json)

The three owners can record a direction of material motion. Its sign depends on the incident field and the booking epoch, and its equal-energy control responds. These ports have no calibrated proper radial distances from the chamber in this experiment. Universal attraction requires a further source-to-range implication. OW-26 and OW-27 remain open on the tested law. [Gravity criteria and remaining observations](../ELIGIBILITY_2026-12-09.md)

From the RER root run the commands below. The reviewer independently propagates the archive incidence matrix, exponentiates both material Hamiltonians and reconstructs the count intervals. Both implementations share the immutable chamber and its calibrated source preparation.

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.gravity_submissions.vacancy_direction.experiment --verify
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.gravity_submissions.vacancy_direction.reviewer
~~~

The producer accepts the mounted archive root with the --archive option. The run uses release 20261203-electric-seams-v1, manifest SHA-256 c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac.
