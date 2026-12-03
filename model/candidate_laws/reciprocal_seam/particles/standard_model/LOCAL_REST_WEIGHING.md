# Weigh a stationary excitation with the observer's own phase hand

The collider figures on this page use the commissioned source at the archived revision. The original compact-cell wiring is deposited in RER. This study supplies its own clock, Ramsey switch and bond meters, so its dated readings can be replayed from that wiring alone. [Authenticated geometry](../../openwave/row_12/submission_preparation/source/compact-cells.json.gz) The electric release requires new receiver records on its flux-carrying seams. [Current preparation and readout](../../coupled/ELECTRIC_READERS.md)

A named observer can directly weigh the stationary compact weak excitation in its own cell. On the tested Level 13 and Level 202 fixtures the excess above the declared vacant-cell comparison is **43 exchange-energy units**. The local clock and independent bond meter agree. The stationarity test leaves the exits open. This protocol does not require measuring an outgoing particle's momentum or fitting a dispersion curve. [Raw observer records](local-rest-weighing.json) · [Replay](local_rest_weighing.py)

## The three observer comparisons

1. **Check stationarity before interpreting the energy.** Prepare one weak stock in the compact mode of an actual 12-port cell. Record occupation at successive local exposures with the full fixture wiring open. The occupied ports have stationary probabilities and the custody meter never detects any of the compact stock outside. In a bright control with the initial stock placed on a mouth, the same meter records about 22.1% outside at exposure 1. In the finite calculation the compact integer vector obeys $(2H)v=86v$ and vanishes at all three gateways. It is stationary for every exposure, not only at the sampled endpoints. Its mode does not require a clamp at the gateways. This is stationarity at native cell resolution on this declared closed-load preparation.
2. **Read the clock and the excitation phase separately.** The same observer's commissioned local hand is a separate copy of the native two-mode cell clock, read at the same comparison epochs. It is not the tag's own changing phase and its local exposure is inferred from its own quadrature counts. A charge-preserving controlled comparison leaves one stock in both interferometer arms. In one arm the real internal seams act for the measured exposure, and in the parked arm just those seams are held. The same external links are applied in both arms. Because both arms preserve the compact shape, their relative phase can be measured on recombination. Divide the unwrapped phase change by the duration inferred from the clock. This reads the energy attributable to the local interaction against a declared parked reference, not an absolute phase or a journal-version count.
3. **Weigh the same excitation against an explicit empty-cell control.** Independently read the unequal-occupation and odd-exchange frequencies on every internal seam, and repeat both measurements on the vacant cell. The difference is the sum of $8P(\mathrm{unequal})+P(\mathrm{odd})$ on the loaded minus the vacant preparation. This comparison gives 43 even if no phase interference is observed. Exterior seam contributions vanish for the compact and the vacant branches of this control.

## Results

| Observer | Phase energy inferred from its hand, exits open | Independent vacant-cell-subtracted bond energy |
|---|---:|---:|
| Level 13, station 573049 | 43.0011 [42.9631, 43.0392] | 43.0001 [42.9667, 43.0334] |
| Level 202, station 1431127786 | 43.0042 [42.9662, 43.0423] | 43.0001 [42.9668, 43.0335] |

Each bank uses 536,870,912 simulated detector draws. Bounds enclose the separately sampled quadratures or bond counts under the declared detector model. The inferred phase rate predicts both held later readouts on both fixtures without refitting. Opening or parking the surrounding gateways gives the same energy. The local native compact mode itself is known from the finite exchange theorem. The new comparison is its direct weighing with separate hand readings and an independently subtracted empty-cell control. [Native compact-mode evidence](https://github.com/muellerberndt/large-defect-collider/blob/65227738cf94125d9d795f996941efe260d80925/science/COMPACT_EXCHANGE_AUDIT.md)

## What this establishes

An observer has a reproducible recipe for the **excess energy of this stationary excitation** on the declared apparatus. There is a measurable number here, not just a proposed test. Neither the clock's own phase nor the tag's phase is a fact at unmeasured times. The measurement uses the comparison records and their calibrated relation.

The energy is stated in exchange units relative to this cell reference. An added offset common to both one-stock arms also added no relative phase. Accordingly the local Ramsey switch alone does not identify an additional energy assigned to the whole charged sector or establish a physical vacuum of a different effective field. The isolated hand is supplied as a separate meter, not yet an archived proper-time readout stamped on v3 history. The result is a direct stationary weighing of this particular mode and reference, not a claim of a free electron mass or an SI calibration.

Replay from RER with the sibling LDC checkout:

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B \
  -m model.candidate_laws.reciprocal_seam.particles.standard_model.local_rest_weighing --verify
~~~
