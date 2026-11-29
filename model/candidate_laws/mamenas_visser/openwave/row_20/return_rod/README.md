# A local round-trip clock for the OW-20 emitter

**OW-20 remains local Partial.** Home and remote observers can range the retained material marker without reading the emitter's potential. A finite first-passage theorem determines the mean round-trip reading from the measured comparison operation. The resulting rod orders all four sets of far shell averages. With this rod, both archived laboratories reject the inverse-distance potential on the cell and all three intact federations. [Timing and clock receipts](results.json) · [Frozen local design](DESIGN.md) · [Original emitter, controls and field measurements](../comparison_green/README.md) · [OW-20 criterion](https://github.com/openwave-labs/openwave/blob/88bc21747808ac6acca23d35e8f2c2372a4906e5/MODELS.md#L124)

## Which number an observer measures

Home starts a retained sector marker at address 0. It increments a local counter on **every offered comparison at home**, including idle ones. On detecting the marker, the specified remote station attaches a one-bit acknowledgement to its committed location read. Subsequent occupied endpoint readings relay that bit. Home records the first returning marker carrying the acknowledgement and its own elapsed count. The round trip needs a local offer counter, the target's sharp sector read and the declared acknowledgement service. The same procedure ranges any occupied test marker with that transfer operation. Neither the field clock, its gain, the source-minus-uniform reading nor a common clock enters the range. The marker's half **mean** round-trip reading defines the numerical rod. A physical spatial interpretation requires an independently established link between this duration and spatial length. [Comparison instrument](../comparison_green/instrument.py) · [Timing implementation](__main__.py)

The archived comparison experiment calibrated the retained endpoint operation against actual SWAP-sign and sharp tag readbacks. With opposite inputs, every sign/destination pair has probability \(1/4\). With a uniform menu of \(K\) edge matchings, each edge appears once and is offered at rate \(1/K\). A single marker therefore has transition matrix \(P=I-L/(2K)\), where \(L\) is the graph Laplacian. The cell uses \(K=30\) singleton edges. Each federation uses eight matchings on the intact incidence. Port 0 has degree \(d=5\) on all four boards. The countdown can thus be performed at one stationary observer using offers at its own port. The schedule, marker, sharp reads and acknowledgement are supplied parts of this instrument. [Original calibration and orientation tests](../comparison_green/README.md) · [OPH uniform-repair and Green identities](../../../../../../Lean/Screen/DiscreteCoulombGreen.lean)

## Finite implication from the clock to the rod

Let \(h_y(x)\) be the expected number of home-local offers until the first arrival at \(y\), starting at \(x\). Finite connectedness and a positive transfer probability on every offered seam give a finite mean. A path from any starting port reaches the target with positive probability in a bounded number of offers. Repeated blocks of this length give a geometric upper bound on the tail. At any unset start the next booking has expected home-local reward \(d/K\). This also holds when that booking brings the marker to its target. First-step conditioning gives

\[
 h_y(y)=0,\qquad h_y(x)=d/K+(Ph_y)(x)\quad (x\ne y).
\]

Thus the grounded equation is \(Lh_y=2d\) at every other port. The connected-network maximum principle makes the solution unique. The symmetric mean-zero Green function satisfies \(LG=I-\mathbf1\mathbf1^\mathsf{T}/N\), so \(h_y(x)=2dN(G_{yy}-G_{xy})\). After a remote read, fresh bookings give the return solution \(h_s(y)\). The **same** home degree enters both legs. Taking \(s=0\) gives

\[
 r(s,y)=\tfrac12(h_y(s)+h_s(y))
       =dN(G_{ss}+G_{yy}-2G_{sy})
       =dN\,R_{\mathrm{eff}}(s,y).
\]

The final equality is the response across \(s,y\) to one injected and one removed unit of current. The timing calculation solves the two absorbing equations using only the schedule. A separate grounded unit-current solve verifies the identity at every enrolled address. The Lean file proves the grounded-column and commute algebra, checks the cell first-step equations on the OPH incidence, and proves the exact held cell residual. The acceptance event depends on the home bookings. The distribution test explicitly sums over bookings silent at home. [Finite proofs](ReturnRod.lean) · [Independent reconstructions](test_return_rod.py)

## What the counters recorded

The two simulated local laboratories each released 8,192 markers for each of three cell targets. The clock stopped on an acknowledged return in all **49,152** launches before the 512-offer cutoff. The two banks measured full mean times of **44.313 and 43.741**, **56.048 and 56.439**, and **59.854 and 60.554**. The exact means are 44, 56 and 60. The complete stopping-time laws use a finite Markov chain tracking marker location and receipt of the remote acknowledgement. Eliminating bookings silent at home gives the next local tick. Across both laboratories and all seven elapsed-time bins, the largest empirical probability deviation was **0.00950**, below the preregistered simultaneous 99% Hoeffding allowance **0.02573**. The exact tail probabilities past 512 range from \(3.71\times10^{-8}\) to \(7.76\times10^{-8}\). Every timeout remains represented. [Full histograms and numerical laws](results.json) · [Independent silent-booking sum](test_return_rod.py)

With the remote acknowledgement disconnected, the two laboratories recorded **992,066 unmarked home arrivals following a remote visit**, and zero accepted round trips by 512 local offers in all 49,152 control launches. The control shares each primary trajectory through its stopping event and follows the measured transfer law to its own cutoff using fresh bookings. With the ordinary delivered registers, the channel preserves each endpoint's sector on the unlike-tag input. A single marker placed at home therefore has zero probability of reaching the remote target. Removing the acknowledgement and changing the carried material test different parts of the timing instrument. [Raw controls](results.json) · [Delivered-channel implementation](../comparison_green/instrument.py)

## Held field comparison

For each preselected graph shell, the field bank samples targets uniformly. A hypothesized \(B+A/r\) consequently predicts \(B+A\langle 1/r_y\rangle\) in that bank. We take the shell average of the reciprocal of each independently determined rod, use the first two shell voltages to determine \(A,B\), and test the third shell's voltage. The table's residual is the archived third voltage minus that prediction, in the existing one-marker clock normalization. Bounds below are rounded outward. The middle column displays arithmetic mean rods to show their scale. [Archived source-0 field readings](../comparison_green/results.json) · [Per-target rods, reciprocal means and both calibrating voltages](results.json)

| Cells | Graph shells | Mean half-return times in home offers | Held residual, lab A | Held residual, lab B |
| ---: | --- | --- | --- | --- |
| 1 | 1, 2, 3 | 22, 28, 30 | [−0.004656, −0.004234] | [−0.004646, −0.004225] |
| 20 | 3, 5, 6 | 1,400.1, 1,733.8, 1,900.1 | [−0.026777, −0.020878] | [−0.027073, −0.021175] |
| 80 | 8, 12, 16 | 8,900.6, 10,543.1, 11,457.8 | [−0.041997, −0.028862] | [−0.041339, −0.028204] |
| 320 | 16, 24, 32 | 48,708.7, 54,572.6, 58,255.8 | [−0.046117, −0.018136] | [−0.045714, −0.017735] |

On the cell the OPH table gives \(V_1=1/90,\ V_2=-7/180,\ V_3=-1/18\). Its constant Green diagonal gives \(r=2dN(G_{00}-V)\) and \(R_{\mathrm{eff}}=11/30,7/15,1/2\). The held voltage minus the affine inverse-rod prediction is **exactly \(-1/225\)**. Both measured intervals contain that number. On the federations the arithmetic mean rods increase and the reciprocal means decrease throughout all far and near triplets. The target means within a shell also vary. On the 20-cell board, for instance, shell 5 has rods from 1,556.2 to 1,996.9 offers while shell 6 spans 1,530.0 to 2,052.9. The ranges overlap. Across all four boards the two laboratories also reject the same equation on near shells 1, 2 and 3. The published cohorts contain **482 distinct board/target pairs** over near and far tests combined. [Exact cell difference](ReturnRod.lean) · [Every receiver and near result](results.json)

The federation rods are first-passage **predictions** for the calibrated comparator on the named boards. Positivity of the grounded inverse encloses the numerical solution. If the computed first-passage solution has fractional residual bounded by \(\epsilon\) against its positive constant right-hand side, then \(h_{\rm calc}/(1+\epsilon)\le h_{\rm true}\le h_{\rm calc}/(1-\epsilon)\). Residuals include a floating-point allowance for the sparse row sums. The receipt rounds the resulting bounds outward and propagates all forecast corners. The archived clocks and their blank/occupied calibration use their prior simultaneous 99% family. The new local timing bins have a separate 99% family. A joint statement involving both families has conservative coverage of at least 98%. The federation rejection uses the archived field family conditional on the specified exact transfer operation. Extrapolation to imperfect physical transfer would require propagating that instrument's measured deviations through its hitting times. [Voltage calibration](../comparison_green/DESIGN.md) · [Numerical enclosures](__main__.py)

## Release scope and reproduction

This packet establishes a measurable duration for returned comparison material. Repeated waits and backtracking contribute to that duration. A universal flight speed, a spatial exterior with the right shell areas and a field calibrated in elementary electric charge remain open. A common change of time units rescales \(A\) and leaves every held residual unchanged. The finite cell theorem and the larger-board rejections apply to this particular timing instrument. The earlier graph-hop cell result retains its own calibration and scope. The candidate remains a local Mamenas–Visser study. The public M10 pin is Interval Echo. [Original spatial and elementary-charge premises](../comparison_green/README.md) · [Submission guidelines](../../../../../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md)

The candidate operation, carrier builder and three federation archives match project commit `6bf94c39e82f255cdcab6e01a8593a3ba70c69d3` byte for byte. The field archive and its comparison instrument are linked local study inputs. Their digest, all three boards, the candidate source, the carrier, the frozen design and the timing measurement source appear in the machine-readable receipt. The design was fixed locally before acquiring these federation rods. It discloses prior access to the earlier graph-hop results. [Design and source identity](DESIGN.md) · [Input hashes](results.json)

From the reverse-engineering-reality root, run

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_20.return_rod --check
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m pytest -p no:cacheprovider -q model/candidate_laws/mamenas_visser/openwave/row_20/return_rod
(cd Lean && lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/row_20/return_rod/ReturnRod.lean)
~~~
