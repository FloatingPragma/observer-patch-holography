# Surveying an outer area at fixed annular volume

Can two observers establish that the same amount of space has a smaller boundary, using their own clocks and light bearings? On the registered spherical-dust exterior of Interval Echo, they can. We gave the reader one inner area standard and hid the source mass, outer radii and exterior field equation. At one common proper volume the three outer-area intervals are disjoint. This is a positive control for the instrument proposed for Reciprocal Seam. The regions here are annuli in the static observers’ orthogonal spatial slice. The Einstein small-ball theorem concerns balls centred on the source. [Original dust carrier and clock](../../../../../interval_echo_published_records/spherical_dust/exterior_reader.py) · [Tagged source and local-ball question](../FIXED_VOLUME.md)

| Source | Outer area divided by 4π from clock and bearing readings | Independent fixture value |
|---|---:|---:|
| Blank | 143.87938 to 144.12067 | 144.00000 |
| Ordinary | 143.40001 to 143.64077 | 143.44078 |
| Held heavier source | 142.92148 to 143.16183 | 143.02939 |

All three regions enclose proper volume divided by 4π of 1216/3. Every survey starts at the same independently standardized areal radius 8. A larger amount of source matter gives a smaller outside area at that volume on this construction. This does not determine the sign of an arbitrary small-ball curvature or the weight of a Reciprocal Seam defect.

## What each observer measures

Two static beacons exchange two marked oblique signals each way along the same reversible ray in a spherically symmetric region. The ratios of local pulse spacings give the outer clock rate divided by the inner rate, denoted by q. The receivers measure the ray’s acute angle to the radial direction at the inner and outer ends, denoted by ψ₀ and ψ. A ray in this static geometry conserves energy and angular momentum. In the receiver’s frame their ratio gives the same impact parameter at both ends, proportional to areal radius times sin(ψ) divided by the stationary clock rate. It follows that

\[
  \frac{A}{A_0}=\left(q\,\frac{\sin\psi_0}{\sin\psi}\right)^2.
\]

This requires two measured bearings on the same reversible branch and a common angular standard. The two clocks can start at different epochs. The published equal-radius records recover area ratio 1 in each arm. Masking the radii on the unequal-radius records gives 2.25 in each arm. Inserting the blank inner bearing into the held-source record gives 1.92396 to 1.92399, which the independent radius survey rejects. [Archived timings and angles](../../../../../interval_echo/openwave/row_27_metric/dust_exterior/dust-clocks.json)

To read volume, a second reflector at the same shell sits on the radial line from the inner beacon. The inner clock registers the outgoing and returning marks. Let x be half their time difference in units where signal speed is one. Spherical symmetry identifies the shell shared by the radial reflector and oblique receiver. A radial interval on the static slice has proper thickness q dx. If H(x) = q A/(4π), the annular proper volume divided by 4π is the integral of H dx. This is why a boundary area measurement alone cannot set the enclosed volume.

## Finite survey and calibration

We enrolled 32 outer shells in each arm. The same coarse survey in all three arms is followed by a finer sweep around the target volume. The reader receives the ordered station labels, inner radius standard, clock bins and two bearings. It first encloses volume at each shell, then selects one shell definitely below the target and another definitely above. Monotonicity of area encloses the area of the intermediate boundary. Each timestamp difference has a two-bin allowance and each oblique bearing a 10⁻⁸-radian allowance. The radial integrations were independently checked against the analytic round trip at every station to within 10⁻⁸ clock units.

A common subset of 13 of the 32 stations still separates all three sources, despite having wider bounds. This subset was selected after the full acquisition. Shifting each observer’s clock origin independently preserves the reconstruction. Giving two successive radial reflectors the same return time makes the reader reject the unresolved strip.

The finite quadrature also assumes H is increasing and convex throughout the surveyed annulus. On the dust fixture these properties follow from its supplied exterior. Write f=1−2μ/r, z₀=√f at the inner station. Then dx/dr=z₀/f and H=r²√f/z₀. Two derivatives give

\[
 H''(x)=\frac{2 f^{5/2}+(6\mu/r) f^{3/2}+(\mu/r)^2\sqrt f}{z_0^3}>0.
\]

The upper bound on each strip is the area under its endpoint secant. For the lower bound, extend the previous strip’s secant from the current strip’s left endpoint. Use zero slope only on the first strip. Interval arithmetic propagates the measured widths and heights throughout. This avoids assuming a source mass when reconstructing the volume. The fixture’s continuum integral and hidden radii enter the independent validation after reconstruction. A different law would need its own justification for spherical symmetry, the common radial and oblique carrier, its clock and area standards, and the bounds within each unresolved strip.

From the RER root run `python -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.tagged_mass_response.annular_survey.survey --verify`. The replay reacquires all marker pairs through the published spherical-dust carrier and checks the counters, control and enclosures. [Acquisition and record-only reconstruction](survey.py) · [Complete readings](readings.json)
