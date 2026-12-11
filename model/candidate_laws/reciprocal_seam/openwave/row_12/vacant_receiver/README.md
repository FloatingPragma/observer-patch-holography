# Reading the charge unit from two facing electrodes

At 67 booked gates on the Level 202 electric release, a retained single exchanged with an initially vacant receiver. The receivers recorded a charge of **+e/3 on 37 transfers, zero on 13 and −e on 17**. The analysis selected by material load and booking. It used only the two facing electric records to read the transferred charge. The unit came from a separate primary comparison in which a double met a vacancy. At the vacant end the raw electrode step was −3 on 67 strict gates and zero on 67. This calibrates the whole weak charge on the simulated instrument. [Observed counts](readings.json) · [Facing electrode records](gates.json)

A full exchange between two singles transfers the difference between their charges. The 67 vacancy readings therefore predict seven signed possibilities for a new pair. Every one occurred among 531 bookings in a disjoint window. Of those, 252 gave fractional steps, including 126 with magnitude 4e/3. The facing end always gave the opposite change and every inverse restored the primary reading. The 4e/3 step is a transfer difference between two occupied ends. The empty receiver is the experiment that identifies an incoming single charge. [Frozen selection and controls](PROTOCOL.md) · [Decoder](measure.py)

| Held change in units of e | −4/3 | −1 | −1/3 | 0 | +1/3 | +1 | +4/3 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Gates | 67 | 17 | 71 | 240 | 55 | 22 | 59 |

These are exact counts of the selected archived gates. Their integer electrodes resolve a single raw step. The two windows provide a retrospective held comparison and give no sampling estimate for the rest of the sphere. The decoder reads no per-stock charge labels. The release that produced those electrodes implements the trace-free port response and its registered charge-to-flux rule. [Specification](../../../SPEC.md#electric-seams)

**What fixes the number?** On all 147 ordered native repair, exchange and withhold columns, total material charge and total colour-stock count are conserved. Adding any common offset times colour count to the charge therefore also conserves it. Every primary repair even preserves the local colour count. Giving a colour one sixth instead of one third leaves all primary flux changes and the weak calibration intact. Transport to the vacancy distinguishes these predictions. A mixture of whole-unit charges also fails on the observed individual steps. An independent process requiring three equivalent colours and the weak doublet together to be electrically neutral would force 3q = e. Preparing that inventory with neutrality already supplied uses the premise to be established. [Native column check](check.mjs) · [Finite implications](ChargeUnit.lean) · [Conditional anomaly theorem and its domain](../forced_response/README.md)

**OW-12 is Partial on Reciprocal Seam, with expected mark 🚧.** The held comparison establishes a sharp fractional reading on the declared law. A requirement that selects its normalization independently of the fractional-charge target is open. A localized string and six identified flavours are separate from the row's reading. [Maintainer ruling](https://github.com/openwave-labs/openwave/issues/783#issuecomment-7554634690)

Release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The raw row IDs, reciprocal slots and all electrode counts are deposited. From RER run the following. Adding `--archive` and the mounted run directory to the Python command independently reselects both cohorts from the material and electric arrays.

```sh
p=model/candidate_laws/reciprocal_seam/openwave/row_12/vacant_receiver
python3 -B "$p/measure.py"
node "$p/check.mjs" ../large-defect-collider
(cd Lean && lean -DwarningAsError=true "../$p/ChargeUnit.lean")
```
