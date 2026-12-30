# Which way did the free payment turn at the fork?

A payment arrived at Y from P. The next observer was F with the donor-formed source and O with either the vacant or directly stocked source. To test turning toward C, use the part of the direction Y→C perpendicular to the incoming line. The incoming displacement has zero component on this axis at any speed. **Both exits have a positive component toward C.** Forming the source increases this component of the outgoing *unit direction* at one fork and decreases it at the other.

| Emitter | Dose | Collar | Formed unit direction toward transverse C | Vacant or direct | Formed minus control |
|---|---:|---|---:|---:|---:|
| …788132 | 48 | 14, 18 | 0.423779 | 0.274235 | +0.149544 |
| …788132 | 96 | 14, 18 | 0.440281 | 0.272606 | +0.167675 |
| …788132 | 192 | 14 | 0.436635 | 0.272723 | +0.163913 |
| …788132 | 192 | 18 | 0.435995 | 0.272383 | +0.163612 |
| 8 or 15 | 48 | 14, 18 | 0.202243 | 0.549845 | −0.347601 |
| 8 or 15 | 96 | 14, 18 | 0.198811 | 0.559348 | −0.360537 |
| 8 or 15 | 192 | 14, 18 | 0.200065 | 0.557314 | −0.357249 |

These are direction cosines on the compensated work ruler. They require no assumption about speeds or endpoint clock phases. Converting them into local optical bearings would require a separate calibration. Since the two source-axis displacements have the same sign, permitting different positive durations allows either ordering of their acceleration magnitudes.

## A comparison with opposite outcomes at any positive durations

Define a plane from the vacant flight's final three positions P, Y and O. Retain those three landmarks and locate F using the purchased distances. **At every dose and collar, F lies more than 0.768 work lengths outside the vacant plane.** Its normal component exceeds 94% of the outgoing work length. At 96 grants the angle above that plane is 71.05° for …788132 and 71.25° for emitters 8 and 15. The two long paths encounter the identical final fork at Y = …788051.

The incoming segment and the vacant or directly stocked outgoing segment have zero displacement normal to this plane. On the formed branch let h be the positive height and u and v the positive durations of the two successive position intervals. The magnitude of the normal second divided difference in acceleration units is 2h/[v(u+v)]. This is strictly positive even for unequal waits. It has no uniform positive size if the durations can grow without bound. If the reconstructed trajectory is twice differentiable on a uniform clock graduation, its projected second derivative equals this three-position reading somewhere between the first and last positions. A zero three-position reading allows excursions between those positions.

A second, retrospective axis gives opposite signs. Project the two outgoing chords perpendicular to the incoming line. Normalize each projected chord and subtract the vacant unit vector from the formed one. The formed and vacant outgoing displacements have opposite projections on this difference because the two unit vectors are distinct. Its orientation uses both observed exits. The vacant plane above needs only the control to define its unsigned normal.

## What the records establish

For the …788132 experiment the earlier [purchases](../PLAN.md) already included …788043, the penultimate sender P. On the two longer paths P was station 12. We restored the exact detection cuts for 8 and 15 and bought one additional column at 12, covering three preparations, three doses and two collars. Each purchase reused the original compensating grants. We verified the source bids, earlier formation, full flight prefix, original zero purchase, and an existing buyer at each dose. Every new work count is checked against its matching receipt. [Measurement plan](PLAN.md)

The calculations use stationary Euclidean chords for the stated subsets. In coordinates based at Y let p point to P, c to C and z to an exit. Range differences give each dot product; subtract (c·p)(p·z)/|p|² from c·z to obtain the transverse product. Its unit normalization gives the table. The four-site Gram matrices are positive definite for each source comparison (Y,P,C,F or Y,P,C,O), and separately for the comparison of the exit to the control plane (Y,P,O,F). The complete five-site distance matrix has Euclidean rank **four** on every tested ruler. The two source-direction cosines are individually measurable in these four-site reconstructions. Combining all five sites into one exact straight-distance three-dimensional chart would contradict the purchased distances. This comparison distinguishes the formed preparation's observed flight. Establishing a gravitational response still requires a source calibration and its connection to physical motion or light.

Run `python3 -ISB read.py` here. The project environment can independently regenerate the 36 added columns with `python -IB acquire.py`. No additional grants were made on the original flight.
