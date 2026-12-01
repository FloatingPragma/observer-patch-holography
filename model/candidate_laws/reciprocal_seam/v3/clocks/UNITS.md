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

## Does the clock frequency identify an excitation?

We recovered the frequency independently for two measured stock classes, two clock arms and two carriers. The census included every reporting source with a terminal booking on Level 10 (3,785,140) and on the radius-3,000 Level 202 slice (2,438,364). Fits for the eight groups ranged from 1.381938 to 1.382123 radians per native exposure unit. Every one of the 244 clock-quadrature counts was consistent with the registered clock gap `(5−√5)/2` at the simultaneous 99% bound under the registered sampling model. Searching the full frequency interval of length 12 between observational aliases left one interval per group, each containing that gap. [Bin counts, fits and input hashes](stock-spectroscopy.json) · [Reproducible stock comparison](stock_spectroscopy.py)

This frequency arises in the detector's hand on both the prepared reference and an original weak pair. A rest-energy gap would require a comparison of the excitation with vacuum or a calibrated energy–momentum measurement. These records identify which clock timed the comparison and supply no such rest-energy observable. [Same-stock mass ambiguity and electron search](../observer_tests/matter/ELECTRON_SEARCH.md)

## What speed observers can determine without choosing a second

On the Lorentz branch the invariant local cone supplies a reference speed. A speed ratio can be measured before absolute time calibration. At one rest receiver, timestamp the launch and return of a candidate echo over two reproducible paths. Repeat with an independently identified null reference on the same paths and local clock. Match or subtract turnaround delays. In a locally inertial region with stationary reflectors and a common, constant two-way propagation speed for each signal, the ratio of the two differences in elapsed times is

$$
\frac{v_{\rm candidate}}{c} =
\frac{T_{\rm ref,far}-T_{\rm ref,near}}{T_{\rm candidate,far}-T_{\rm candidate,near}}.
$$

This two-way experiment uses one receiver's clock and cancels a common fixed delay within each pair. Multiplying an established ratio by the SI value of c gives m/s. Repeating the comparison in independently calibrated observer frames tests invariance. The necessary release and return detector effects, calibrated clock at both events and independent cone reference have yet to be recorded together in v3. Defining the reference cone by the candidate echoes would force agreement by construction. A null arrival tests propagation. Electromagnetic coupling and transverse response supply separate information about particle identity. [OPH invariant-speed and calibration premises](../../../../../paper/tex_fragments/OBSERVERS_SYNTHESIS_SECTIONS.tex) · [V3 receiver experiment](../observer_tests/photon/README.md)

Run `python3 -B model/candidate_laws/reciprocal_seam/v3/clocks/unit_identifiability.py` from the RER root to reproduce both counterexample assignments from the archived native receipts.
