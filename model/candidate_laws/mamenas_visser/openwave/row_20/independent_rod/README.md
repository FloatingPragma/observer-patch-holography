# Authenticated return times exclude a common straight rod

On each of five enrolled four-observer cohorts, the same two-rail instrument gives six reciprocal half-return times that violate a necessary Euclidean distance identity. The largest product of opposite-pair ranges exceeds the sum of the other two by exactly **40 squared half-return ticks** in every cohort. The contradiction holds under any common conversion from arrival ticks to length. The range transfer tested here therefore cannot locate a straight-chord interior receiver for the original charge experiment. [Frozen witness and controls](DESIGN.md) · [Complete keyed counts and routes](records.json)

| Carrier | Two smaller opposite-pair products | Largest product | Lower bound on common relative tolerance |
| --- | --- | ---: | ---: |
| Original 20-owner board | 36, 50 | 126 | 9.519% |
| Original 80-owner board | 24, 35 | 99 | 12.867% |
| Original 320-owner board | 16, 25 | 81 | 16.859% |
| Level-13 archived formation incidence | 16, 25 | 81 | 16.859% |
| Level-202 archived formation incidence | 20, 30 | 90 | 14.589% |

The four points are chosen on the registered incidence before key acquisition. Each station supplies a local counting clock with one appointment per contact and obtains its elapsed reading from the first authenticated return. The remote station's independent challenge bit enters the reply only on receipt. Both directions and both simulated banks agree on all six half-return times. The five cohorts recorded 122,467 correct replies, 413 erasures and zero wrong keys. The held-contrast control has 24,576 erasures and zero accepted replies. The supplied equal-length tetrahedral timing control records 24,548 correct replies and 28 erasures. Its six equal half-return distances pass the same test with the same two-rail decoder. [Acquisition](measure.py) · [Original range instrument](../ranged_field/metrology.py)

For Euclidean points and one anchor at the origin, inversion $x\mapsto x/\lVert x\rVert^2$ gives the separation of two inverted points as $d_{ij}/(d_{0i}d_{0j})$. Multiplying an inverted triangle inequality by the three positive anchor distances gives Ptolemy's inequality. If every reported distance may differ from its Euclidean counterpart by a relative tolerance $\epsilon$, a largest product $M$ and smaller product sum $S$ require $M(1-\epsilon)^2\le S(1+\epsilon)^2$. The lower bounds in the table are rounded down. These inequalities refer to the measured event times and preserve the unknown conversion factor. They give a necessary test for a common straight-chord identification in any Euclidean dimension.

The level-13 acquisition checks the reciprocal port labels in the USB formation records. The level-202 acquisition uses the certified pilot incidence and verifies the center's 48-sweep overlap with the 1,000-sweep center export, including the initial sector word and every exported comparison and detector record in that overlap. The pulse apparatus supplies its own appointments on the logged surface routes. The 1,000-sweep match confirms the formation input for the local continuation. [Formation sources and query instructions](../../../../../../docs/research/LSS202_DATA.md)

The original charge's independent first-arrival forecast and fresh rotor work agree at ports 27 and 192 on the 320-owner board. Across the two simulated stations, observed work lies in [0.53676, 0.54416] and [0.67141, 0.68020] in inherited normalized chart units, respectively, including the count and calibration allowances of the [original instrument](../boundary_arrival/README.md#acquisition-precision-and-scope). Both work intervals lie inside their respective forecasts at each station. The source reversal, 001 reference and exposure are inherited from the original apparatus. This exercises the source and readout together on the same board whose echo clock fails the straight-rod test. The experiment leaves curved or otherwise independently calibrated interior ranging as a separate premise, together with source and work calibration on that construction. [Source and finite response identity](../boundary_arrival/README.md#finite-implication)

From the repository root, pass the USB formation directory, the pilot record and topology objects, and the 1,000-sweep center export.

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_20.independent_rod.measure \
  "$USB" "$PILOT/pilot.records.npz" "$PILOT/pilot.topology.npz" \
  "$LONG/center.records.json"
```

## Held comparison with a common curvature radius

On the original 320-owner board, the level-13 formation sphere and the level-202 slice, a second four-station survey shares an enrolled station with the initial survey. The instrument keeps the same authenticated half-return clock. Both new simulated stations recover all six booked distances in each cohort. The table gives the long-pair distances from the two surveys and the radii they would independently require if those relay times were minimizing geodesic distances on one round sphere. [Keyed survey and calibration counts](curved-rod.json)

| Carrier | Original survey, ticks | Held survey, ticks | Required radii, in half-return tick units |
| --- | ---: | ---: | --- |
| Original 320-owner board | 9 | 2 | \(9/\pi\) and \(2/\pi\) |
| Level 13 | 9 | 2 | \(9/\pi\) and \(2/\pi\) |
| Level 202 | 10 | 2 | \(10/\pi\) and \(2/\pi\) |

In each survey, a long pair \(a,b\) and two stations \(u,v\) satisfy \(d(a,u)+d(u,b)=d(a,v)+d(v,b)=d(a,b)\). The measured separation \(d(u,v)\) strictly exceeds \(|d(a,u)-d(a,v)|\). Both intermediate stations would lie on the same segment if the long pair had a unique minimizing geodesic, in which case the separation would equal that absolute difference. This excludes the standard simply connected flat and hyperbolic distance models. On a round sphere only antipodal points have more than one minimizing geodesic, so each pair requires \(\pi R=d(a,b)\). The two requirements conflict within each carrier and stay unequal under any shared conversion from ticks to length.

This extends the straight-rod result to the common round-sphere interpretation of the enrolled surface relay times. An interior range still requires a receiver with a separate light or material ruler and a same-source work comparison. [Survey replay](curved_rod.py)

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_20.independent_rod.curved_rod \
  "$USB" "$PILOT/pilot.records.npz" "$PILOT/pilot.topology.npz" \
  "$LONG/center.records.json"
```

## A material ruler at the same charge ports

Launch a retained material marker at port 0 on the intact 320-owner board. After its first departure, each receiver latches whether the marker reaches it before returning home. Equal offer rates and the measured one-half transfer probability on unlike stocks make the next *move* uniform over incident edges. Skipping waits preserves the order of local visits. Both simulated stations record the joint three-target visit mask for 131,072 independent excursions, including launches that hit none. The keyed two-rail echo at the same ports supplies the other ruler. The charge-source and rotor readings at 27 and 192 come from the registered work experiment. Port 207 is a held range check.

| Port | Keyed half-return ticks $d$ | Probability $p$ of a material visit before return, from the calibrated walk |
| --- | ---: | ---: |
| 27 | 5 | 0.123411 |
| 192 | 4 | 0.159755 |
| 207 | 9 | 0.102921 |

The material length is proportional to $1/p$: for a walk starting at a single fixed home, $p=1/(d_0 R_{0i})$, where $d_0$ is the home degree and $R_{0i}$ is the effective resistance of the unit-edge network. This also makes the rod proportional to the mean commute duration on this board with a fixed home clock. The harmonic first-hit calculation independently predicts all six measured probabilities across the two stations. On the one-dimensional calibration guide both stations authenticate the three echo lengths and the same forward walker resolves $p=1/d$ at each target. Delivering the original comparison stock preserves the local sign probabilities and parks the marker. A single conversion between the two rulers therefore requires $dp$ to agree. On the charge board the two station intervals for this product lie inside [0.5964, 0.6456] at port 27 and [0.8886, 0.9759] at 207, with the simultaneous binomial allowance. Those intervals are disjoint at each station. This rejects the material-to-relay calibration over the three ports. An interior charge-work claim requires an independently addressed receiving event and a ruler that transfers to it. [Excursion instrument](material_ruler.py) · [Individual trajectory sampler](material_excursions.cpp) · [Joint visit counts](material_ruler.json) · [Common-scale implication](../../observer_atlas/smart_batch/ObserverComparisons.lean)

Replay from the repository root with `OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -m model.candidate_laws.mamenas_visser.openwave.observer_atlas.smart_batch.compare 20`.
