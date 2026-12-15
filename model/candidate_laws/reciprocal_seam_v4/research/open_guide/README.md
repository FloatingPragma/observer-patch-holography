# Can a local counter and a parked charge agree on a rest energy?

**They agree to seven decimal places on this experimental release.**
At zero initial tip field the kinetic reading gives .04056216 to
.04056224 phase units. The donor measures .04056218 to .04056222
against a parked lower. A third comparison measures the rest
preparation by its work. Changing the field changes all three readings.

This is a finite measurement of a charged mode relative to its
apparatus. The experiment supplies the spatial frame and the occupied
exchange rule. It has no laboratory calibration or independent
identification of the electron. OpenWave row 02 stays open.

| Simulated reading | Initial field 0 | Initial field −1 |
| --- | ---: | ---: |
| Two local kinetic traces | .04056216 to .04056224 | .01376606 to .01376613 |
| Donor clock, two receivers | .04056218 to .04056222 | .01376608 to .01376611 |
| Donor clock, three receivers | .04056218 to .04056222 | .01376607 to .01376612 |
| Work on the uniform input after one count | .03837 to .04218 | .01227 to .01608 |
| Mean energy of a local addition on the prepared four-receiver guide | 1.24678 | 1.25187 |

Intervals round outwards. The last line is a calculation over all
accepted words. The [instruments](READINGS.md) use separate sampled
records. One phase unit costs six v4 work units. One count is a complete
booked exposure on the named receiver's counter. Matching count
durations across receivers and stability for long waits are assumptions.

## How can observers check this?

* **1 · Substrate.** A [strict repair](lane.py) puts a lower at R in
  half the trials. R offers it to A₀. The [open guide](GUIDE.md)
  replaces the separate conjugate stocks of the [ring](../source_motion/README.md)
  with vacancies among ordinary lowers at B. Each transfer changes
  at most four links. The release is a simultaneous sum of local
  terms with coherent reserves. This is a separate proposal for the
  [v4 candidate](../../SPEC.md).
* **2a · Observer measurements.** A₀ on the two-receiver guide and
  A₁ on the three-receiver guide count filtered arrivals. R compares
  a return with storage. A and B compare local work probes on blank
  and loaded trials. Two copies of the short guide accept the two
  projections of a signed spatial frame.
* **2b · Shared records.** The receivers match the trial, field,
  paid source outlet, setting, count and terminal outputs. The
  [four-receiver test](validation.py) passes all 140 forecasts for
  unfiltered occupations, including the admission and miss rates.
  The [two-source test](exchange.py) passes all 240 angular forecasts
  from single-source measurements.

Three controls limit the inference. An extra price on the moving
guide shifts R's reading but leaves fixed-number motion unchanged.
A permanent copy of the input route removes the angular dependence.
The [ordinary delivery check](ordinary.py) reproduces the isolated
two-count arrival probability .997189. Leaving the bridges active
changes this local reading to .502882. The extra apparatus needs a
separate booking. A universal transfer of v4 results would require
further evidence.

## Replay

Run in the model test environment from the repository root.

```sh
python -m model.candidate_laws.reciprocal_seam_v4.research.open_guide
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs model.candidate_laws.reciprocal_seam_v4.research.open_guide
lean -DwarningAsError=true model/candidate_laws/reciprocal_seam_v4/research/open_guide/Reading.lean
```

The [replay](__main__.py) emits seeds, counts, forecasts, balance
checks and controls. The [Lean file](Reading.lean) checks scalar
identities. The [construction](GUIDE.md) gives the finite operator
argument. The [instrument definitions](READINGS.md) give the uncertainty
bounds and the [angular comparison](SPIN.md) tests exchange.
