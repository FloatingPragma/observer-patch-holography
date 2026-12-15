# Can a charged signal predict what the source pays?

**Four receivers measure an energy of .04056219 to .04056222 from
the motion of one added negative charge.** This is the symmetric rest
energy on a specified guide with zero initial field at each tip. A
second instrument gives .040185 to .040832 from the work of switching
off an electric pulse. One phase unit is six v4 work units. Each count
is one complete exposure on a receiver, with matched controls.

This candidate uses reversible creation and annihilation to propagate
the signal. The price follows from the [ordinary contact](../native_pairs/CABLE.md)
and changes with its electric preparation. The experiment has no
laboratory scale or identification of the physical electron. Row 02
remains open.

| Reading on the same proposed release | Zero field | Lower field −1 |
| --- | ---: | ---: |
| A alone, two kinetic shifts on a stationary reference | .040562190 to .040562213 | .013766083 to .013766105 |
| A alone, interference on the initially empty guide | .040562194 to .040562207 | .013766087 to .013766100 |
| From two moving occupation frequencies | .040562180 to .040562221 | .013766034 to .013766155 |
| Work divided by twice the blocked yield, positive pulse at count 24 | .040185 to .040832 | .013593 to .013941 |

Intervals round outwards. The [instruments and count bounds](READERS.md)
give the assumptions and separate uncertainties. The estimates share
a law, contact selection and source. They test distinct readings.
A common charge-odd term leaves them all unchanged.

## What makes the comparison possible?

* **1 · Substrate.** The [release](RELEASE.md) opens a charged pair
  across two different paths. The two amplitudes cancel for uniform
  motion. An occupied seat blocks creation there. A change to the
  occupied exchange sign changes a local probability by .0655 or more.
  The four-receiver replay checks actual occupation words in three
  charge sectors. A [reversible supply](SUPPLY.md) accounts for the
  connector work, including the parked partners.
* **2a · Observer measurements.** A₀ through A₃ receive the lower,
  B₀ through B₃ its conjugate. C prepares one accepted charge and
  keeps its partner. A measures differences between moving ports and
  a stationary one. Two receivers with an electric phase change check
  [four predictions](forecast.py) from those differences. On the
  initially empty guide all 256 [local forecasts](receivers.py) pass.
  A separate pair of home detectors resolves the exchange contrast.
* **2b · Shared records.** The parties match release identifiers,
  chosen ports, reciprocal electric readings, local counts between
  bookings, refusals and terminal signs. The smaller guide repeats
  the instrument on two sites per bank. Common settings and count
  calibration are supplied. A spatial pitch is a phase comparison
  between adjacent receiver ports. These data give no metric in metres.

## What changes the interpretation?

The [stationary reference](reference.py) takes work to prepare.
The accepted localized addition at zero field has .79960 of its
excess charge at the source receiver and mean energy .26518. A
uniform addition costs .04056220. The difference is resolved.
A localized signal is a superposition of moving lines.

The [compatibility check](delivery.py) recovers the bare positive
v4 contact on a vacancy and one lower with conversion disabled.
Leaving conversion active changes the two-count probability of
isolated delivery from .997189 to .432185. A merger with the
registered release would have to explain when the extra coupling
operates. The spatial address, signed interchanges, coherent
routing, conjugates and the preparation apparatus are supplied.
No general preservation of the baseline follows.

## Reproduce the comparison

Use the model test environment and run from the repository root.

```sh
python -m model.candidate_laws.reciprocal_seam_v4.research.source_motion
python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/research/source_motion
lean -DwarningAsError=true model/candidate_laws/reciprocal_seam_v4/research/source_motion/Reading.lean
```

The [replay](__main__.py) emits simulated counts, forecasts, work
balances and controls. The [Lean identities](Reading.lean) cover
the scalar steps. The operator arguments concern the declared
finite construction.
