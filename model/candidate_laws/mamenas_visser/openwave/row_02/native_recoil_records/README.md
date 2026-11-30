# Native orbital records from the optical phase challenge

Both simulated stations recovered the sign of the calibrated phase challenge in the **local orbital after a sharp native comparison and a recorded location**. They recovered the same contrast again at the next archived clear port, at one quarter of the rate per gateway arrival. The controls that copied the exit address first or booked the disjoint onward seam first gave zero-compatible signed contrasts. The first native sign probability also distinguished zero kick from either nonzero magnitude. That dependence prevents this public tape from serving as an unconditional coherent free continuation on the span of the tested preparations. [Design](DESIGN.md) · [All detector counts](records.json.gz) · [Independent decoder](verify.py)

The sources are the intact level-12 and level-13 gateway releases from the optical experiment, cells 4194413 and 16777454. Both launch phases and all 46 gateway histories remain in each bank. The two phase-plate magnitudes come from the held optical winding records using one supplied reference rod. Independent quadrature counts calibrate each plate. The native bookings use the actual archived exit seam A/B and the fixed clear onward port C. Each terminal orbital receiver uses the calibrated exit-clock frame carried through the recorded local endpoint turns. This choice of axes leaves the native material and bookings untouched. [Source range, optical units and preparation](../gateway_optical/README.md) · [Archived third-port choice](../gateway_exit_continuation/README.md)

| Measured signed contrast at the larger phase magnitude | After the A/B sign and location | After receipt at C |
| --- | ---: | ---: |
| Level 12, circular-extreme Y | [−0.15468, −0.14852] | [−0.04110, −0.03494] |
| Level 13, circular-extreme X | [0.14035, 0.14651] | [0.03291, 0.03907] |

The contrasts weight the terminal quadrature by the first A/B sign and divide by all gateway arrivals in that bank, including the ones that stay behind. The intervals above contain the pooled bounds over both stations and launches. The independent decoder also checks the two original gateway sign cohorts separately. The maximum discrepancies from the separately counted forecast are **0.001046** locally and **0.000515** at C. The largest signed contrast upper bounds in absolute value are **0.005441** after copying the exit address and **0.005754** when B/C is booked first. Under opposite kicks, the native signed and addressed rung records agree bin by bin within the counting intervals. All reported count intervals use a simultaneous 99% family. [Acquisition](measure.py) · [Count definitions and tests](verify.py)

## What the finite implications establish

The incoming mark and the same mark turned by the registered exit rotation $R$ produce the independent source contrast. Write their orbital records as expectations on $\rho$ and $R\rho R^*$. The two coherent exit alternatives interfere when A/B is compared. At either resolved site with native sign $s$, reversing the link phase from $-q$ to $+q$ changes the orbital detector weight by the corresponding component of $s\sin(q)(\rho-R\rho R^*)/4$. The site record permits a local orbital comparison in the carried frame. Each of the two native B/C signs forwards a quarter of the B branch to C, so summing those signs gives the measured quarter relation. A rung population reads the same record on $\rho$ and $R\rho R^*$, while a transverse quadrature can distinguish them. Recording the exit location before the A/B comparison or booking B/C first removes the kick-odd effect from the tested record laws. [Checked component identity](RecordedRecoil.lean) · [Adaptive record-phase cancellation](../BranchPhase.lean)

The native A/B positive-sign fraction drops by **0.02395–0.02870** per gateway arrival from zero to the larger phase magnitude. An unconditional isometry on a coherent span would leave each compatible public record branch proportional to its common output. Indeed, the unconditional output of a pure input would be pure, so each branch must be collinear with it. Applying linearity to two independent inputs and their sum fixes the proportionality scalar on their span. The finite record-weight identity then makes the sign probabilities constant there. The observed input dependence rules out that factorization for this scheduled measurement on the tested span. A restricted band or a different registered path requires its own test. [Finite record-weight identity](RecordedRecoil.lean)

These records establish native transport of an internal phase tag with a location and a public sign. The numerical challenge and orbital tag provide no native linear-momentum or free-energy calibration. The optical circular-band recoil implication remains established on the supplied guide, and **OW-02 remains Partial**. [Measured guide recoil](../gateway_optical/README.md) · [Common-shell premise](../charged_recoil/ChargedRecoil.lean)

Replay from the RER root.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_02.native_recoil_records.measure
.venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_02.native_recoil_records.verify
(cd Lean && lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_02/native_recoil_records/RecordedRecoil.lean)
~~~
