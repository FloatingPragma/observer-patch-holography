# Does a Mamenas-Visser defect carry a clock?

**A polarized defect turns after release.** A local observer can remove the launch apparatus, let the same seam operate, and detect a periodic change of spin with three fixed analyzers. Each turn takes its strength from SWAP measurements on the two current materials. There is no Interval Echo trigger in this experiment. An unpolarized defect has stationary one-time spin counts. Its two-time spin correlations reveal a turn if observers keep their matched records. The local OW-03 grade is **Partial**. The public M10 cell is **untested** on its own pin. [Official criterion and cells](https://github.com/openwave-labs/openwave/blob/88bc21747808ac6acca23d35e8f2c2372a4906e5/MODELS.md#simplest-test-per-criterion) · [Design](DESIGN.md) · [Finite calculation](METHOD.md)

## What the observers can see

On a uniform host, three separately prepared pure defects started with a polarization along x, y or z. Repeated bookings of one seam gave their mean spins a common turn of **0.25888 radians per local completion** in the ideal SWAP limit. Two independent simulated labs inferred **0.25824** and **0.25804** from terminal spin counts after one completion. A pure launch along the rotation axis showed at most 0.00445 displacement at the recorded appointments, including the small changes in turn axis from finite SWAP banks. An unpolarized launch gave a spin magnitude below 0.00291 in both count records. A polarity-reversing change to the law reversed the observed sense of rotation. [Oriented release](POLARIZED_RELEASE.md) · [Direct detector counts](polarized.json)

A localized **unpolarized** defect admits a different reading. Alice records one of three spin outcomes and Bob records another on the released defect. Each sees equal probabilities for the three labels. Matching their trial numbers reveals the rotation. Alice can also measure a stored entangled triplet at the end, with the defect untouched during flight. The two protocols give the same joint probabilities. Independent reference and defect stocks give zero signed correlation. At 128 completions the weakest measured spin response was above 0.999 in both native runs. On the same bookings a law choosing either rotation sense with equal probability gave 0.1513 and 0.1517. [Joint records](records.json) · [Which seam acted when the order varies](incident_order/README.md)

## Does it tick at the rest energy?

Keep the unpolarized defect and the original sector word fixed. Changing the surrounding first-triplet material from uniform to pure shifts the turn from **0.171234 to 0.258881 radians per completion**. Either host has the same five neighboring sector-zero addresses. The angle ratio is exactly **$4/\sqrt7\simeq1.51186$** on the registered cell. The excess sum of squared seam mismatches doubles. Interpreting that sum as rest energy and calibrating on the first material predicts **0.342468** in the second. Both independent count comparisons reject this prediction at joint 99% coverage. The first lab's held phase interval was [0.2407, 0.2781] against a predicted [0.2959, 0.3883]. [Readings and uncertainty](METHOD.md) · [Checked ratio](MaterialClock.lean)

**OW-03 is on HOLD.** The preparation supplies the standalone spin orientation. A start measurement or a supplied correlation enables the unpolarized two-reader clock. The rate also depends on the material and on how seams are booked. An independent rest energy and a calibrated proper-time record for this same excitation would decide the physical identification. Interval Echo's polar-ring experiment supplies an independent rest reference and finds the larger line on its empty host. Mamenas-Visser supplies a direct local polarization signal, with an unresolved relation to rest energy. [Interval Echo comparison](../../../interval_echo/openwave/row_03_clock/polar_island/README.md) · [RER internal-clock theorem and hypotheses](../../../../../Lean/Geometry/InternalClockRestFrequency.lean)

## Replay

From the RER root, both check commands reproduce their saved simulated draws without writing files. Replace `--check` with `--read` for the observer estimates and intervals.

```sh
.venv/bin/python -B -m model.candidate_laws.mamenas_visser.openwave.row_03.measure --check
.venv/bin/python -B -m model.candidate_laws.mamenas_visser.openwave.row_03.polarized --check
.venv/bin/python -m pytest -q model/candidate_laws/mamenas_visser/openwave/row_03
(cd Lean && lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/row_03/MaterialClock.lean)
```
