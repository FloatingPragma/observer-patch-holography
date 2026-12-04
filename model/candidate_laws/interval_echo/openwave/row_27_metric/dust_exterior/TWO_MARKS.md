# Reciprocal redshift from two off-axis light marks

Two held beacons on the *spherical-dust construction of Interval Echo with published records* measure the frequency of two identifiable light marks in each direction. Their angular separation is 120°. Both occupy areal radius 12 in the equal-radius control. In a separate preparation the first beacon is held at radius 8 and the second at 12. The two emitters use different local origins, proper emission intervals (5/4 and 7/4), and a different photon momentum for each mark. The receiver timestamps each individual crossing of its radius and angular marker. It retains the wave covector there for a second frequency comparison. These records exercise Bernhard's off-axis metric experiment on its own calibrated source. [Off-axis light and echo](../../../../reciprocal_seam/openwave/row_26/four_routes/README.md) · [Spherical-dust clocks and original radial 2-to-4 survey](../../../../interval_echo_published_records/spherical_dust/exterior_reader.py)

| Source | Measured frequency ratio, radius 8 to 12 | Measured frequency ratio, radius 12 to 8 |
|---|---:|---:|
| Blank | 0.999998442–1.000001558 | 0.999998887–1.000001113 |
| Ordinary | 0.996471656–0.996474756 | 1.003538873–1.003541112 |
| Held | **0.993834748–0.993837836** | **1.006200561–1.006202808** |

The separate covector measurements on the held rays give 0.9938361132 outward and 1.0062021159 inward. At equal radius the recorded periods match in both directions for every source. On the held equal-radius path, the same beacons measure a bend of 0.08080650 radians and 0.50946964 units of excess round-trip proper time. Equal clock rates can accompany both optical effects on a calibrated metric. [Recorded marks and bearings](dust-clocks.json) · [Comparison with the proper return](../../../../reciprocal_seam/openwave/row_26/four_routes/dust_light.py)

The two-mark and radial acquisitions use the published null Hamiltonian and independently held material clocks. The source counts are (ordinary, collar) = (1/3, 0) and (1/3, 8/33) in the two occupied preparations. The shell gain of 1/4, area radii, material-clock action and null carrier are supplied by this construction. The clock calibration from the ordinary source predicts the held mass length 0.143939393939 in its units. At static radii the lapse ratio gives a square frequency ratio of 141/142 on the ordinary outward link and 1527/1546 on the held link. The held off-axis frequencies are predictions of that calibration. The reciprocal comparison reverses angular momentum and exchanges the named clocks. [Source lottery and exterior action](../../../../interval_echo_published_records/spherical_dust/PROOF.md) · [Exact clock predictions and flat-chord test](test_dust_clocks.py)

Each of the 24 emissions is propagated separately in carrier time. The ray must arrive within $10^{-9}$ radian of its beacon. A separate static null quadrature, transformed to the carrier clock at the same two radii, agrees within $10^{-8}$ time units on each flight. Each local clock rounds its registered $2^{-44}$-unit tick count into $2^{-20}$-unit bins. The table allows one bin per interval and twice the flight-time cross-check tolerance. These are numerical and detector resolution intervals. The equal-radius receiver bearings and combined reciprocal legs also reproduce Bernhard's measured static bearing and proper echo. The dust source-to-metric rule has no demonstrated map to the electric-source stocks, phase gain or booked hands of Reciprocal Seam. [Acquisition and checks](dust_clocks.py)

Run the acquisition and its checks from the repository root.

```sh
python -m model.candidate_laws.interval_echo.openwave.row_27_metric.dust_exterior.dust_clocks
python -m pytest -q model/candidate_laws/interval_echo/openwave/row_27_metric/dust_exterior/test_dust_clocks.py
```
