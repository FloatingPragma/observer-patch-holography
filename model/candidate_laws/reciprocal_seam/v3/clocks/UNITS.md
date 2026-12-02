# How fast does an observer's clock run?

A native observer can count successive committed versions of its journal. On a booked appointment it can also measure a two-mode material clock at port zero. The complete Level 10 data recover 1.381997 radians per unit of booked exposure outbound and 1.381940 on the round trip. Both 99% simultaneous intervals contain the predicted gap Δ = (5 − √5)/2. The selected Level 10 observer's 6,143 productive journal entries have no accompanying phase sample. For those entries the archive establishes order and reports which observations arrived at each version. [Native hand measurement](../CLOCKS.md#local-level-10-material-spectroscopy) · [Observer's journal](../runs/level10-observer0.json)

The separately instrumented Level 1 control advanced the same hand by π/6 exposure units on each semantic commit. This advances its phase by Δπ/6 radians or 0.115163834 hand revolutions. Parking the hand and pulsing it once per new arrival produced distinguishable controls on exactly the same history. A modular description assigns a parameter to the flow of a noncommuting observable relative to a faithful reference. On this two-mode hand, with the indicated Heisenberg orientation, matching that flow for every parameter value requires log ρ = κH + aI and a calibrated assignment of exposure x = κu to modular parameter u. The journal's commutative label algebra alone has stationary modular action. [Clock controls and modular criterion](../CLOCKS.md) · [Operational time and imported physical calibration](../../../../../paper/observers_are_all_you_need.tex)

## An exact test of SI identifiability

Grant two extra hypotheses for this counterexample. Suppose a receiver advances exactly one calibrated π/6 pulse per commit, and suppose an independently identified light signal travels exactly one equal-length hop per pulse. These hypotheses make the inference *easier* than it is in the release. The two assignments below preserve every native preparation, clock angle, click and version. They also give precisely 299,792,458 m/s to the supposed null signal.

| Assigned time per pulse | Assigned length per hop | Commits per second under the pulse hypothesis | Hand revolutions per second |
|---:|---:|---:|---:|
| 1 ns | 0.299792458 m | 1,000,000,000 | 115,163,834.271 |
| 2 ns | 0.599584916 m | 500,000,000 | 57,581,917.135 |

We applied both assignments to the measured Level 2 sharp-report arrivals. Receiver 5 read the reports from sources 99 and 74 at versions 4 and 5, at enrolled distances 4 and 5. Receiver 14 read them at versions 5 and 8, at distances 5 and 8. Changing the source's initial load changed each arriving report. Under the two assignments receiver 14's eight-hop receipt would represent either 2.398339664 m in 8 ns or 4.796679328 m in 16 ns. The distinct assignments have exactly the same ratio by rational arithmetic. Source word interventions left the two receivers' material rows unchanged in all 14,976 matched comparisons. The observed propagation in this example is the delivery of an initial sharp-load report. [Arrival measurements and controls](../observer_tests/photon/results.json) · [Reproducible calibration counterexample](unit_identifiability.py)

In general, if the observer's calibrated light cone gives ĉ native length units per native time unit, fixing c sets the **ratio** of the SI scales to L₀/T₀ = c/ĉ. Multiplying both L₀ and T₀ by any positive number preserves every native readout and every velocity ratio. The Lean theorem about two tick declarations proves the corresponding frequency ambiguity. One independent frequency reference would fix T₀. For example, a measured and identified unperturbed caesium-133 ground-state hyperfine frequency of f̂ cycles per native time unit would give T₀ = f̂/9,192,631,770 seconds per native time unit. With T₀ known, an observed interval of δ native time units spans δT₀ seconds. A local repair cadence requires those δ values between commits. [Formal calibration and non-uniqueness theorem](../../../../../Lean/Thermodynamics/PhysicalCalibrationImport.lean) · [BIPM defining constants](https://www.bipm.org/en/measurement-units/si-defining-constants)

## Trying one native pulse per Planck time

Take one applied material exposure of π/6 as the tick and assign it one Planck time, \(t_P=5.391247\times10^{-44}\) s. This choice uses an operation the observer's hand can detect. The registered hand advances \(\Delta/12=0.115163834\) turns per pulse, where \(\Delta=(5-\sqrt5)/2\). Its predicted period is therefore \(12t_P/\Delta=4.68137\times10^{-43}\) s. The independent Level 10 outbound clock fit gives \(2.13617\times10^{42}\) cycles/s under that assignment. The SI scale is supplied to both calculations. [Native clock counts and fitted gap](results.json) · [CODATA Planck units](https://physics.nist.gov/cuu/Constants/Table/allascii.txt)

In the added Level 202 beacon experiment the hand received one pulse per productive comparison. The first and seventh tagged turns were 52 pulses apart at each station, equivalent to \(2.80345\times10^{-42}\) s under this assignment. Dividing the independently read phase advances by \(\pi\Delta/6\) gives 51.99835 pulses at the source and 51.99963 at the receiver. The same two stations could make this comparison using only their hand readings and the shared identities of the seven signals. [Beacon receipts](../../openwave/row_28/beacon_observation/results.json)

Extending the added one-pulse cadence to *every* productive comparison would assign \(49151t_P=2.64985\times10^{-39}\) s to observer 0's Level 13 readout through its last productive entry, and \(3000t_P=1.61737\times10^{-40}\) s to its recorded Level 202 prefix. These are projections of an instrument setting. The archived journals measure how many comparisons produced new facts. [Level 13 record](../runs/level13-observer0.json) · [Level 202 prefix](../runs/level202-r3000/level202-central.json)

The local light-flight prediction is one Planck length per pulse, since \(ct_P=\ell_P\). If the adopted cell area \(A_{\rm cell}=1.6309682414\,\ell_P^2\) and an independently surveyed observer ruler share the same proper-length scale, the predicted distance per pulse is \(0.783028\sqrt{A_{\rm cell}}\). The square root of that area supplies a comparison unit. Assigning a distance to a particular seam requires a measurement. A timed free signal on independently surveyed near and far paths can test this joint clock and ruler assignment. [Screen area calibration](../../../../../paper/tex_fragments/DISCRETE_SPHERICAL_CAPACITY.tex) · [Receiver tests](../observer_tests/photon/README.md)

The OPH cosmology paper also considers a clock based on the cell's area. It assigns a link length \(\sqrt{A_{\rm cell}}\) and a light-crossing time \(\sqrt{A_{\rm cell}}/c=\sqrt{P_\star}\,t_P\). If one native material pulse is identified with this crossing, its duration is \(1.27709\,t_P\). For the same native pulse, that convention predicts one square-root cell-area unit of light travel, while the Planck-pulse assignment above predicts 0.783028. Both use the identity \(t_P=\ell_P/c\). An independent proper-distance survey and an elapsed pulse count for the same null signal would distinguish the assignments. [Two clock choices in the cosmology paper](../../../../../cosmology/oph_cosmological_vacuum_and_structure_formation.tex#L204)

### Does screen area set the observer's distance?

The cosmological census assigns area to a refined screen triangle. An observer's radar distance is inferred from a specific launch, reflection and return in its reconstructed spacetime. The two quantities can be related by a theorem with a shared physical metric. The existing port-frame theorem explicitly requires that identification and uses a cut area per port sector. Its definition differs by a factor of twelve from the per-echosahedron area convention. Separately, identifying the complete screen with a round de Sitter horizon sets its areal radius to \(\sqrt{A_{202}/(4\pi)}\). Neither comparison by itself assigns a local radar range to a neighbour. [Port metric and area conventions](../../../../../paper/screen_microphysics_and_observer_synchronization.tex#L1414) · [Lean attachment hypotheses](../../../../../Lean/Screen/SeamCurrentPhysicalMetricAttachment.lean#L34) · [Whole-screen identification](../../../../../paper/tex_fragments/DISCRETE_SPHERICAL_CAPACITY.tex#L23)

We tested both pulse durations against all 244 measured clock quadratures across Level 10 and the Level 202 slice. Both reproduced the same click probabilities to numerical precision and had zero measurements outside the existing simultaneous 99% bounds. The detector measures accumulated phase: multiplying its elapsed-time unit by a factor divides its inferred angular frequency by that same factor. For the first through seventh Level 202 beacon marks both stations recorded 52 pulses, corresponding to \(2.80345\times10^{-42}\) s or \(3.58027\times10^{-42}\) s under the respective assignments. In the independent ranging survey the same central observer recorded six pulses around a transverse circuit and eight in reverse. Its clock therefore resolves a direction-dependent delay in that service. The observations leave the absolute pulse duration undetermined. [Clock comparison code](bulk_ruler_comparison.py) · [Ranging instruments and controls](../../openwave/row_28/waist_test/README.md)

Reproduce the calibration comparison from the RER root:

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.v3.clocks.bulk_ruler_comparison
```

An independently identified null signal and a clock calibrated as proper time permit two-way radar ranging in the observer's local rest frame. Comparing two absolute pulse durations additionally requires an independent length or frequency on those records. Using a common physical ruler for two stationary reflectors, with separately measured turnaround delays, supplies such a comparison if the ruler already has an absolute calibration. A ruler expressed only in local pulse units leaves the absolute scale free.

## Does the clock frequency identify an excitation?

We recovered the frequency independently for two measured stock classes, two clock arms and two carriers. The census included every reporting source with a terminal booking on Level 10 (3,785,140) and on the radius-3,000 Level 202 slice (2,438,364). Fits for the eight groups ranged from 1.381938 to 1.382123 radians per native exposure unit. Every one of the 244 clock-quadrature counts was consistent with the registered clock gap `(5−√5)/2` at the simultaneous 99% bound under the registered sampling model. Searching the full frequency interval of length 12 between observational aliases left one interval per group, each containing that gap. [Bin counts, fits and input hashes](stock-spectroscopy.json) · [Reproducible stock comparison](stock_spectroscopy.py)

This frequency arises in the detector's hand on both the prepared reference and an original weak pair. A rest-energy gap would require a comparison of the excitation with vacuum or a calibrated energy–momentum measurement. These records identify which clock timed the comparison and supply no such rest-energy observable. [Same-stock mass ambiguity and electron search](../observer_tests/matter/ELECTRON_SEARCH.md)

### Transferring a clock reading into seconds

The 3,528,248 outbound reference bookings on Level 10 gave 0.11516563 hand revolutions per booked pulse of π/6, with a joint 99% count enclosure of [0.11515102, 0.11518082] on the registered frequency branch. We used that one calibration to predict all 32 clock-quadrature counts for the Level 202 slice, spanning two stocks and both arms at 2,438,364 appointments. Every count agreed within the simultaneous predictive bound. A 0.1% slower target clock exceeded the bounds on 13 counts and a 0.1% faster target clock exceeded them on nine. Inverting the target counts gives a common Level 202 to Level 10 hand-frequency ratio within [0.99975254, 1.00018563] at joint 99% coverage under the registered counting model. The measurements transfer a booked exposure unit across these two preparations. [Input counts](stock-spectroscopy.json) · [Transfer receipt](frequency-transfer.json) · [Test code](frequency_transfer.py)

Assigning one nominal Planck time per booked pulse gives the instrument hand a conditional frequency of \(2.1361594\times10^{42}\) Hz. Its 99% count enclosure is \([2.135888,2.136442]\times10^{42}\) Hz at the nominal Planck time. CODATA gives a separate standard uncertainty of \(6.0\times10^{-49}\) s on \(t_P\). These bookings measure phases at the material source and carry no independent determination of seconds per pulse. Inferring proper seconds between individual receiver repairs requires a clock reading at each endpoint and a physical duration standard. [Transfer receipt](frequency-transfer.json) · [CODATA Planck time](https://physics.nist.gov/cuu/pdf/all.pdf)

Suppose a booked hand advances by \(d\) revolutions per pulse. Across the same two events, observers count \(M\) revolutions of that hand and \(N\) periods of an independently identified standard of frequency \(F\) hertz. The hand frequency is \(MF/N\) hertz and a pulse lasts \(dN/(MF)\) seconds. The SI second assigns exactly 9,192,631,770 Hz to the unperturbed caesium-133 ground-state hyperfine transition. Using this standard requires identifying the transition and comparing both readings over the same interval. The booked stock records contain a single two-mode hand. [SI second](https://www.bipm.org/en/si-base-units/second) · [OPH physical calibration import](../../../../../Lean/Thermodynamics/PhysicalCalibrationImport.lean)

If the joint measurement encloses \(d\) in \([d_-,d_+]\) and the positive hand frequency in \([f_-,f_+]\) hertz, the pulse duration lies in \([d_-/f_+,d_+/f_-]\) seconds. An observer with that clock calibrated to proper time can assign radar range \(c\Delta t/2\) to a stationary reflector from a return of independently identified light, with turnaround delay removed. Applying this to the native guide requires the release and return to appear on that same clock. [SI metre](https://www.bipm.org/en/si-base-units/metre)

Reproduce the clock transfer from the RER root.

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.v3.clocks.frequency_transfer
```

## What speed observers can determine without choosing a second

### Which clock records accompany the radial guide?

In the 80-observer preparation, receivers 7 and 64 each distinguished two positions on the added wave guide. Dividing each receiver's farther measured range by its nearer one gives 6.900 and 7.256 respectively. Dividing the far lower bound by the near upper bound, and the far upper bound by the near lower bound, gives joint 99% enclosures of [5.768, 8.739] and [6.087, 9.101]. Both cover the independent seven-to-one path ratio. A uniform change of the length unit cancels from this observable. [Guide acquisitions and their scope](../spacetime/RADIAL_FIELD_EXPERIMENT.md) · [Fractional range and uncertainty proof](../../../../../Lean/Geometry/RadialModeReadout.lean)

We decoded the native terminal records and the two source arrivals at these exact four addresses, using the same 80-observer archive digest as the guide experiment. Sources 5 and 67 each recorded port-zero clock comparisons at raw and corrected exposures of 98 and 182 units of π/6. Each receiver held its nearby source’s detector comparison copy. Neither receiving row contained a local terminal clock acquisition. The near and far sharp reports first appeared at journal versions 1 and 7 for each receiver. The guide sampled phase at a supplied common dwell. These data yield four fitted ranges and no receiver-clock measurement of the associated flight times. [Native receiver record format](../../coupled/row_schema.json) · [Endpoint readout and conditional SI values](radial-clock-comparison.json) · [Reproduction](radial_clock_comparison.py)

For a numerical illustration, suppose an independently identified null signal traverses one guide seam per pulse and assign one Planck time to each pulse. The fitted source-5 ranges would then be \(1.642\times10^{-35}\) m at receiver 7 and \(1.135\times10^{-34}\) m at receiver 64. Conditional on that conversion, their respective 99% detector intervals are \([1.328,1.920]\times10^{-35}\) m and \([1.107,1.168]\times10^{-34}\) m. These bounds treat the adopted nominal Planck time as fixed and describe the guide's measurement error. Assigning two Planck times per pulse doubles every length and elapsed time while preserving all measured amplitudes, their ratios, and the assumed null speed. The missing absolute scale is measurable through an independently identified duration or frequency standard. [BIPM defining constants](https://www.bipm.org/en/measurement-units/si-defining-constants) · [CODATA Planck time and standard uncertainty](https://physics.nist.gov/cuu/Constants/Table/allascii.txt)

Reproduce the endpoint comparison from the RER root.

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.v3.clocks.radial_clock_comparison
```

### A two-way speed ratio

On the Lorentz branch the invariant local cone supplies a reference speed. A speed ratio can be measured before absolute time calibration. At one rest receiver, timestamp the launch and return of a candidate echo over two reproducible paths. Repeat with an independently identified null reference on the same paths and local clock. Match or subtract turnaround delays. In a locally inertial region with stationary reflectors and a common, constant two-way propagation speed for each signal, the ratio of the two differences in elapsed times is

$$
\frac{v_{\rm candidate}}{c} =
\frac{T_{\rm ref,far}-T_{\rm ref,near}}{T_{\rm candidate,far}-T_{\rm candidate,near}}.
$$

This two-way experiment uses one receiver's clock and cancels a common fixed delay within each pair. Multiplying an established ratio by the SI value of c gives m/s. Repeating the comparison in independently calibrated observer frames tests invariance. The necessary release and return detector effects, calibrated clock at both events and independent cone reference have yet to be recorded together in v3. Defining the reference cone by the candidate echoes would force agreement by construction. A null arrival tests propagation. Electromagnetic coupling and transverse response supply separate information about particle identity. [OPH invariant-speed and calibration premises](../../../../../paper/tex_fragments/OBSERVERS_SYNTHESIS_SECTIONS.tex) · [V3 receiver experiment](../observer_tests/photon/README.md)

Run `python3 -B model/candidate_laws/reciprocal_seam/v3/clocks/unit_identifiability.py` from the RER root to reproduce both counterexample assignments from the archived native receipts.
