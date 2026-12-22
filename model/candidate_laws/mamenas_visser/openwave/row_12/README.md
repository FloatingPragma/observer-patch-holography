# Does a fractional force reading determine the surrounding winding?

**OW-12 is Partial.** One calibrated rotor unit resolves the two central materials at \(-1/3\) and \(+2/3\). Either charge can be surrounded by exactly the same five overlaps, and either can be retained while the loop signal changes sign. This directly tests a proposed identification of electric charge with the phase on the nearest five-seam ring. [Source and instrument choices](DESIGN.md) · [Complete detector counts and tapes](results.json)

Two simulated labs used all twelve central ports on the registered cell. Each measured its sector, the kick delivered by its three distributed comparisons, a separate kinetic-work clock, and both quadratures of a five-copy cyclic-permutation interferometer on fresh copies at its neighbouring ports. The momentum and odd kinetic-work readings both cover the fractional values for every preparation and exposure. On the specified geometry the following outward-rounded envelopes cover the simultaneous intervals from both pointings, all centres and both labs. The phase measurements have at least 99% joint counting coverage. The calibrated mechanical measurements have at least 99% joint coverage separately, giving at least 98% for the combined comparison. [Independent mechanical calibration](../observer_metrology/charge/README.md) · [Instrument implementation](__main__.py)

| Quantity | At release | After one or five rim bookings |
| --- | --- | --- |
| Impulse with central material 0, in calibrated charge units | [−0.33852, −0.32819] | [−0.33852, −0.32819] |
| Impulse with central material 1, same units | [+0.66024, +0.67314] | [+0.66024, +0.67314] |
| Real cyclic amplitude, either radial polarization and either central charge | [−0.20211, −0.19464] | [−0.18247, −0.07375] |
| Real cyclic amplitude, uniform rim and either central charge | [+0.99738, 1] | [+0.99738, 1] |

The measured cyclic amplitude is \(\operatorname{tr}(P_1P_2P_3P_4P_5)\). Rephasing any single constituent ray leaves every projector and their product unchanged. On the launch textures the spin-one loop lies on the negative real axis. Assigning \(+\pi\) or \(-\pi\) to its principal argument cannot distinguish the two helicities. The open-path detector also reads a bypass. Moving its terminal phase by \(\pi/3\) changes its quadratures at fixed material and fixed closed loop. In the uniform control the calibrated amplitude changes from 1 to \(1/2+i\sqrt3/2\). The OPH seam theorem classifies gauge-equivalent connections by their closed holonomies. An open segment needs its endpoint references. The interventions rule out a unique map from this measured rim to the calibrated impulse on these sources. An independently identified quark string whose endpoint-referenced partial winding determines its own electrical force would close the outstanding premise. [Finite OPH holonomy classification](../../../../../Lean/Screen/SeamU1HolonomyClassification.lean) · [Literal five-copy permutation check](test_rim.py) · [Closed-surface winding experiment](../row_01/README.md)

From the repository root, replay the archived comparisons and the instrument cross-checks.

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_12 --check
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m pytest -q model/candidate_laws/mamenas_visser/openwave/row_12
~~~
