# Time the excitation with the observer's clock

The collider figures on this page use the commissioned source at the archived revision. Reproducing them requires the original LDC fixtures, pulse settings and detectors. The electric release requires new receiver records on its flux-carrying seams. [Current preparation and readout](../../../coupled/ELECTRIC_READERS.md)

OpenWave asks for a self-starting, frequency-rigid oscillation with $\hbar\omega=mc^2$. In OPH the operational test is a phase comparison on repeated preparations, dated by a calibrated observer clock in the excitation's measured rest frame. The observer reads two terminal detector settings and an independent energy meter. The phase belongs to the comparison. The elapsed time belongs to the observer's history. [OpenWave benchmark](https://github.com/openwave-labs/openwave/blob/main/MODELS.md#simplest-test-per-criterion)

## Level 202 replay

Observer **1431127786** repeats the published Wasm birth on footprint **4293383343**. One arm uses the inward swap and compact detector, keeping the accepted branch along with the preparation's outcome counts. A second arm records the untreated birth. Both trials reproduce the deposited integer detector records. On the accepted branch, separate location cohorts at 17 stops give **92,488 home-cell readings and zero exterior or partner-cell readings**. The joint 99% upper escape bound is **0.142% per stop**. This constrains stationarity within the guide at cell resolution. [LDC preparation and comparators](https://github.com/muellerberndt/large-defect-collider/blob/0c9ce43a87c16bf4dabc0dceb2ba740bc99a2d0e/science/BIRTH_HERALD.md) · [Public trial (archived apparatus source)](https://github.com/muellerberndt/large-defect-collider/blob/65227738cf94125d9d795f996941efe260d80925/docs/LSS/campaign-herald.html)

The source observer runs the existing two-frequency port-zero hand in the laboratory replay. Each acquisition joins the clock and phase detectors by the fixture's appointment key. The clock frequencies come from the separate cell calibration, with all four hand sign banks recorded at each stop. The reducer only sees the counts and event order. It estimates the phase rate from the endpoints and checks all 15 interior phase comparisons. A separate irregular clock schedule keeps the same start and end exposures and shifts the odd stops. The detector recovers those shifts from the clock signs. [Clock construction](ATTACHMENTS.md) · [Observer counts](observer-readout.json) · [Executable replay](observer_readout.py)

| Observer clock | Elapsed from recorded signs | Phase advance | Angular rate |
| --- | ---: | ---: | ---: |
| Fast hand | $3.99830\pm0.01195$ | 12.01063 rad | 3.00393, 99% interval [2.93727, 3.07099] |
| Slow hand comparison | $3.99959\pm0.03129$ | 12.01063 rad | 3.00297, 99% interval [2.92224, 3.08496] |

The independent seam-energy survey gives **3.02556 [2.74338, 3.30774]** against the guide reference, consistent with the rate in the declared exchange units with $\hbar=1$. This is the phase readout on the selected compact branch, timed by the observer's hand. Both evolve during a shared laboratory exposure. The primary journal has no matching phase stamps. [Clock and journal distinctions](../../../CLOCKS.md)

## What the reference establishes

The existing Wasm terminal meter samples the real and imaginary overlap relative to the stored launch orbital. A separate explicit two-arm control uses a compact sample and an equal-charge uniform reference in the one-cell exchange model. The observer reads the two quadratures by recombining the arms. The rate is $|E_{\rm sample}-E_{\rm reference}|/\hbar$. Giving both occupied arms the same extra energy leaves the joint signs unchanged. This control explains the agreement with the guide energy and why the reference must be identified independently before calling the phase a measurement of rest energy. In a separate empty-chamber balance the uniform reference stock itself costs about 40 exchange units. [Fixed-stock identifiability](../../row_02/native_mass_identifiability/README.md) · [Deposited two-arm control](observer-readout.json)

The untreated birth has zero overlap with the compact branch on this aperture. Its recorded return visibility changes with time, and its several frequencies remain distinguishable from the selected line. The level of localization shown by the accepted branch leaves a reconstructed inertial rest frame to test. The finite mass-shell theorem identifies that frame when independent records give zero spatial momentum, and the rest-phase theorem then fixes the rate for an independently established rest energy. The simplest follow-up is to keep the same observer clock and terminal phase detector, add a calibrated zero-momentum comparison, and measure the same excitation's energy using an independently identified physical reference. The official row also requires the law to generate the sharp component from the ordinary preparation. [Mass-shell rest condition](../../../../../../Lean/Geometry/MassShellKinematics.lean#L99) · [Rest-phase theorem](../../../../../../Lean/Geometry/ProperTimeInternalAction.lean#L366) · [Filing audit](../CLAUSE_AUDIT.md)

## Replay

With the sibling LDC checkout and Node available, run from the RER root in the project Python environment:

```sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_03.local_clock_fringe.observer_readout
```
