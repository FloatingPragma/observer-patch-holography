# Can the Level 202 electric lead be timed in the reconstructed volume?

The original Level 202 booking behind LDC footprint **4290827250** does not yield a speed. The booked receiver's complete material record is identical for idle and every allowed non-idle terminal word. The source has a working local hand. Neither the receiving cell nor the original partner logs an arrival of the same excitation on a clock. [Authenticated measurements](native-flight-timing.json) · [Executable replay](native_flight_timing.py)

## What the observers can compare

The archived active cell `1430275750` formed a pair with `1430275929` across gateway slots 0 and 2. It has a separate terminal appointment with `1430275751` across gateway slots 1 and 1, at material mouths 0 and 3. The earlier LDC electric-current assay starts from this pair, applies a preliminary swap and reads a moving weak stock at `1430275931`, two enrolled gateways from the original source. That cell is not a destination of the original terminal appointment.

We matched every original byte at the source, original partner and booked receiver. Then we held the native booking, source stock, chart, analyzers and random draws fixed and compared each of the 156 non-idle words to idle. These are exact counterfactual replays of a single archived booking, not 156 new preparations.

| Record | Matched word interventions with a difference |
| --- | ---: |
| Active source's clock exposures or hand read | 156 of 156 |
| Original partner's bits in the joint replay | 48 of 156 |
| Booked receiver's complete 48-byte record | 0 of 156 |
| Ordinary journal inputs | 0 of 156 |

The original word 136 gives source exposures 98 and 182 in native exposure units. These time the source's chart-and-return procedure. The original and parked receiver read the same byte, 18, which carries the source's two active bits and the stock class. Both other material endpoints have empty clock fields. The local path search covers 3, 5 and 7 enrolled neighbours at one, two and three hops. No terminal result feeds another booking or sensor outside the source, original partner and one-hop receiver. A held-stock control on another booking in the same release changes its receiver's byte from 10 to 9 with the same matched method. [Native terminal writes](../../coupled/coupled_run.cpp#L199) · [Held-stock control](full-history-intervention.json)

In the formed-pair branch the source's two active bits are drawn independently of the word. The word changes the probability that each partner bit equals the corresponding active bit. On the kernel's fair-draw model, the partner bit has the same one-half marginal for every equality probability. The 48 matched changes therefore check a **joint spin correlation**, not the local detection of a source tag. The absence of an arrival in this interface is exact for the tested terminal-word intervention. It does not exclude every other preparation or possible emission mechanism. [Native decoder](../../coupled/coupled_decode.py) · [All-core material route census](slice-flight-census.json)

## What would close the speed premise

First identify a carrier-free signal by a changed source preparation that blind remote detectors can distinguish. Hold the carrier and ordinary report channels fixed, and require the same source tag at independent receiving events. Then survey two physical baselines in the same reconstruction independently of that signal and timestamp the arrivals. A round trip to stationary reflectors lets one observer do this without cross-synchronizing clocks. For baselines (L_1,L_2), round-trip proper times (	au_1,	au_2), and separately measured turnaround delays (d_1,d_2), the common two-way speed would be

\[
v = \frac{2(L_2-L_1)}{(\tau_2-\tau_1)-(d_2-d_1)}.
\]

Use a third baseline to check the timing prediction and independent moving-observer records to check invariance. Count a leading arrival only at a sensitivity shown to recover the same feature across ranges. A calibrated source hand, graph hops and a clocked guide mode do not supply this set of records. Gauge forcing identifies the electromagnetic direction under its stated hypotheses. It does not identify the partner correlation or a carried modulation as a transverse null wave on the native volume. The finite null propagation implication can be used once its field, event placement and clock premises are tied to this same signal. [Ranging and event placement](../../spacetime/README.md) · [Gauge and photon premises](IDENTIFICATION.md)

From the RER root, set `MATERIAL` to the released Level 202 table directory, `TABLES` to the native response table and `LDC` to the collider checkout. Reproduce with

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.observer_tests.photon.native_flight_timing "$MATERIAL" "$TABLES" "$LDC/docs/LSS/data/received-current.json" --verify model/candidate_laws/reciprocal_seam/observer_tests/photon/native-flight-timing.json
```
