# Does the released unit behave as a conserved charge?

**OW-01 remains Partial.** Two observers independently recover the published +1 cyclic winding on each 90-booking Mamenas–Visser release. Three further ordinary bookings erase that unit on both source histories. A second instrument reads the directions of the same circular polarizations. Their signed spherical degree starts at +1 and first reaches zero after twenty additional bookings in each fully connected cell. These are directly testable failures of two specific charge assignments on the prepared twelve-port source. [Counts from the continued releases](retention_counts.json.gz) · [All continuation readings](retention_results.json) · [Design and sources](DESIGN.md)

| Shared reading | First published word | Second published word |
| --- | --- | --- |
| Original cyclic meter at visits 35, 36 and 37 | +1, 0, +1 | +1, 0, +1 |
| Polarization degree throughout the original 91 stops | +1 on 84 stops, 0 at visits 22–28 | +1 on all 91 stops |
| Cyclic winding / polarization degree / refined spin-one winding at visit 90 | +1 / +1 / +2 | +1 / +1 / +2 |
| Visit 90 with the commutator omitted on the identical archived settings | Cyclic +2, degree +1 | Cyclic +2, degree +1 |
| First resolved cyclic departure after the released +1, with fresh live bookings | Third booking, 0 | Third booking, 0 |
| First resolved degree departure on the same continuation | Twentieth booking, 0 | Twentieth booking, 0 |

Both observing stations agree on each table entry. At the third continuation booking, the four direct cyclic intervals together lie within [−0.060, +0.063] turns. At the twentieth, the four degree intervals lie within [−0.068, +0.068]. Both intervals at visit 90 enclose +1 on each original word. The original cyclic meter correctly withholds a result on eleven of the 91 historical positive-source stops in each station and word, including visits 22–28. At those near-antipodal releases the higher-count polarization meter resolves the degree. All refused outcomes and measurement costs are retained. [Original-word counts](counts.json.gz) · [Every interval by station, source and visit](results.json)

## Why the two measured integers differ

The native source consists of circular spin-one polarizations on the first triplet. Write \(S(n)=i\widehat n\) and \(P(n)=(S(n)^2+S(n))/2\). The registered zero-quadrupole turns are real proper rotations. They carry \(P(n)\) to \(P(Rn)\), keeping the source in the same circular preparation class throughout the experiment. At each port, three independently calibrated spin-component meters with outcomes −1, 0 and +1 recover the polarization direction. No spin-half material is supplied to this readout. [Actual generators and turns](../../../candidate.py) · [Detector acquisition](measure.py)

For three directions \(a,b,c\) in face order, put

\[
b_{abc}=\tfrac14[1+a\cdot b+b\cdot c+c\cdot a+i\,a\cdot(b\times c)].
\]

The two-component projector \((I+n\cdot\sigma)/2\) gives this expression by Pauli multiplication. Its circular spin-one ray is the symmetric tensor square. Consequently the three-stock Ramsey instrument has amplitude \(B_{abc}=\operatorname{tr}(P(a)P(b)P(c))=b_{abc}^2\). The two readouts test this face by face on actual detector counts. Across both experiments the largest coherent-source discrepancy is 0.410 times its simultaneous counting bound. Reversing the Ramsey quadrature wiring breaks this comparison in the test suite. The supplied two-mode unit standard still gives a cyclic +1, and the uniform linear source gives cyclic zero. Both control preparations leave the full direction-degree readout unresolved. [Finite overlap and branch identities](CoherentWinding.lean) · [Instrument controls](test_winding.py)

For the shortest-geodesic filling of a face, twice the principal argument of \(b_{abc}\) is its signed area. Thus \(d=\sum_f\arg b_f/(2\pi)\) is the oriented degree and the corresponding smooth spin-one line has Chern number \(2d\) in the archived orientation. The finite-edge cyclic reader measures \(W=\sum_f\arg(b_f^2)/(2\pi)\). Principal arguments satisfy

\[
W=2d-\sum_f k_f,\qquad
k_f=\frac{2\arg b_f-\arg(b_f^2)}{2\pi}\in\{-1,0,1\}.
\]

The 90th-visit +1 has one net phase wrap. Three successive shared-edge midpoint subdivisions of the **observed directions** recover +2 on both histories. This diagnoses the earlier particle assignment while reproducing the archived +1 count independently. The midpoint values describe the specified geodesic interpolation. A different interior filling can agree with every original vertex and cyclic reading and add a whole sphere inside one face. A constructive test inserts that sphere in a disk with constant boundary. A physical continuum theory must identify its interpolation or provide additional interior observations. [Geometric degree on lattice triangles, Berg and Lüscher](https://doi.org/10.1016/0550-3213%2881%2990568-X) · [Solid angle of a triangle, van Oosterom and Strackee](https://doi.org/10.1109/TBME.1983.325207) · [Midpoint and branch decoder](headline.py)

## Separation, reunion and fractional readings

At radial launch the two complementary open sets of ten native faces each read half a unit of **axis degree**, with all eight station/region intervals inside [0.4898, 0.5102]. Their reunited closed surface reads +1. Under ordinary continued service the observers can also resolve zero and negative integer degrees. The finite integrality theorem applies to any admissible closed surface. It does not imply that the law preserves the integer from one service to the next. [Raw closed and open readings](results.json) · [Closed-edge implication](../FaceWinding.lean)

The new separation arm restores each +1 release, disconnects the ten cross-region seams for one sweep, then reconnects the cell for two sweeps. The public record includes all 90 opportunities, 80 actual services and every new comparison count. Separate circular reference caps enclose the two six-port groups. The exterior consists of these capped regions plus an oriented belt. Each laboratory records the following degrees on both histories. [Live settings, cap clicks and bookings](retention_counts.json.gz) · [Closed regions and belt decoder](retention_headline.py)

| Opportunities since release | North | South | Belt | Whole |
| --- | ---: | ---: | ---: | ---: |
| 0 | 0 | 0 | +1 | +1 |
| 30, after separated service | 0 | 0 | 0 | 0 |
| 60, one sweep after reunion | 0 | 0 | 0 | 0 |
| 90, two sweeps after reunion | −1 | 0 | +1 | 0 |

This split experiment exposes two open halves, whole regional integers on closed enclosures and disappearance of the exterior unit. An elementary charge on independently isolated daughters would require a persistent law-selected observable of those materials. The earlier force-balance experiment does exclude two half-strength deposits from a single supplied sector marker. The winding texture gives a blank electric-sector response in that calibrated instrument. The finite OPH centre theorem would exclude isolated half-charge daughters if the physical daughter representations obey its centre action and the meter realizes the corresponding electromagnetic generator. Those are precise alternative premises for this row. [Regional electric deposits and centre theorem](../separated_caps/README.md) · [Returned-stock conservation theorem](../retained_winding/README.md) · [OpenWave treatment of genuine invariants](../../../../../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md#8-rows-1-2-4-and-7)

## Counting, scope and replay

The 1,164 station panels use 1,436,913,789,566,976 ideal **simulated** readout trials, aggregated as binomial/multinomial counts. This total excludes the separately recorded SWAP banks that set the repair turns. The hard near-antipodal direction banks used 2⁴⁰ trials per axis. Both experiments together allocate 116,496 of 131,072 simultaneous Hoeffding or zero-event binomial bounds for at least 99% coverage conditional on the booked sources and instrument calibration. Every unreported face branch can refuse. For each normalized direction the error bound is twice the component-box radius divided by the measured vector length. The three dot products and scalar triple product propagate these errors into a single complex disk. Each phase disk must avoid zero and the negative real cut. Its angular interval enters the closed integer test. The qutrit instrument also carries its independently measured impurity error. Statistical confidence does not quantify a different coupling, unknown physical calibration or unrestricted continuum reconstruction. [Counting formulas](headline.py) · [New live source replay](continuation.py)

For isolated standard-library replay, copy the two headline scripts, both compressed count files and both result files into one empty directory. The acquisition replays and tests run from the RER root.

~~~sh
python3 -I -B headline.py
python3 -I -B retention_headline.py
~~~

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_01.charge_closure.measure
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_01.charge_closure.continuation
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m pytest -q -p no:cacheprovider model/candidate_laws/mamenas_visser/openwave/row_01/charge_closure
(cd Lean && lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/row_01/charge_closure/CoherentWinding.lean)
~~~
