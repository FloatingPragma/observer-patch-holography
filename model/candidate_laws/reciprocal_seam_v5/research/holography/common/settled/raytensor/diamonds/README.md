# Can the first shared reply serve as a clock?

[Question and registration](PLAN.md) · [Derivation](INTERVAL.md) · [Timing the source](DURATION.md) · [Counts](replies.json) · [Charge fringe](duration.json)

**2a · What the observers do.** At D a clock starts on a specified
record. A second record closes a window. Was there time in between
for a comparison with two answers? Change the window length and count
how often it stays empty. This gives a clock with no angular survey or
pair of equal tallies in its decoder.

**2b · What agrees.** On the [Level 202 fork](PLAN.md), D's empty
intervals recover the spatial scale of the mark ruler. Their bounds
overlap both the independent A,C clock and the angular survey on all
110 comparisons. A second measurement at the displaced setting Y
distinguishes the two proposed clock normalizations at unit gain.
A single copied answer gives the same one-end rates and fails the
comparison. These are fresh simulations with a specified response
protocol. The primary pass records the opening.

**What fails.** When H and Y time the two source exposures on a
running charge clock, the proposed duration per report is too long
by at least a factor of ten under the common calibration tested here.
[Including delivery](DURATION.md) does not fix that comparison for
either retry rule. An elapsed time for one accepted source report
remains to be established. The first-response result concerns the
geometry of the specified comparisons. It leaves the physical
identification in the [spacetime paper](../../../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
open.

**A second time scale from the field.** D's [unsigned waiting
experiment](THERMAL.md) determines the midpoint of the unique
thermal two-point continuation of the signed comparison in D's
statistical units. If the source shares that thermal time, its
two banks give **14.23 and 14.25** units per report, consistent
with π²/log 2. Both intervals exclude the charge timing above.
Thus the observer comparisons separate two proposed clocks.
Matching the field scale to a physical source remains an
independent hypothesis.

**What a freely running probe reads.** With a sharp launch at
D, [a persistent component](PERIOD.md) of all eight occupation
signals advances by exactly the same quarter turn per completed
release list as per source report. The two modes have the
thermal population ratio on one of three balanced preparations.
At the centre the population order reverses. The comparison
survives changing the neutral to a negative with balanced fields.

## Two names for Y

Add 1600534000 to D, B, A, C, X, Z, U, T, H, Y at
782, 777, 730, 731, 728, 776, 729, 550, 556, 559.
Y in the survey is the probe setting (0,1/2,0). Y in the H,Y
charge clock is home 1600534559. No evidence places that home at
the probe setting.

The [source and shutter](../coincidence/CENTRE.md) are held fixed
during each comparison. The clock uses distinct reports and a
different stopping question from the angular and A,C detectors.
It shares their preparation and the response law at each end.
The two-word order, the uniform density of proposals per statistical
service and the requirement for two independently recorded answers
are part of this instrument. The choice of two answers was informed
by the proposed four-volume law. This is a test of a construction.
A selector built into the apparatus cannot establish that physical
events select themselves that way.

## Readings

At the displaced setting compare the square of the clock rate on
each drive to its square on an independent blind control. The mean
of the two ratios is exactly one for the mark ruler. Including
information in the blanks changes the predicted mean.

| Rest gain | Mean minus one, first window, parts per billion | Second window | Full-information prediction |
|---|---:|---:|---:|
| 1 | [−13.25, 11.36] | [−14.18, 12.05] | −680.75 |
| 7/128 | [−11.50, 13.11] | [−13.35, 12.89] | −0.00609 |

The common gain **leaves the two predictions tied** in this test.
Gain one is a separate rest preparation. The two opposite responses
there differ by 233.34 to 233.40 parts per million in the first
window. The copied control gives 116.65 to 116.71. The [counts](replies.json)
include empty windows. The small direct run also records failures.
The high precision comes
from grouped sampling of the declared probability laws at 2⁶⁰
virtual windows per question. A smaller direct check gives **4979
empty windows in 8192** in 2,907,143 proposals.

On the eleven common-gain filters, use the three axial differences
at each of the first ten to forecast the eleventh. These values
divide out the declared gain and the calibrated exposure.

| Squared projection | Predicted by ten filters | Held reading |
|---|---:|---:|
| Normal | [1.1614, 1.5945] | [1.3183, 1.4253] |
| Oblique tangent | [0.1032, 0.6537] | [0.3677, 0.3837] |

The interval width matters. The held questions admit a shared
tensor. Neither a shared physical event for all filters nor a
common freely falling frame follows from that fit.

## Reproduce

Use the OPH requirements, Node 22.14 and the
[pinned Collider](https://github.com/muellerberndt/large-defect-collider/tree/bdc6d678ede93b2f9f143dc8f764bf515510fa3f).
Set `OPH_LDC_ROOT` to that checkout. From OPH run

```sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.raytensor.diamonds
python -B -m "$m.experiment" "$OPH_LDC_ROOT"
python -B -m "$m.reading"
python -B -m "$m.duration" "$OPH_LDC_ROOT"
python -B -m "$m.spectrum" "$OPH_LDC_ROOT"
python -B -m "$m.period" "$OPH_LDC_ROOT"
python -B -m "$m.population" "$OPH_LDC_ROOT"
python -B -m pytest -q -W error -o consider_namespace_packages=true "$(echo "$m" | tr . /)"
```

[Collider replay](return.mjs) checks the source hashes and exposes
the existing gate in memory. [OPH checks](contacts.py) exponentiate
the generators independently. The [interval simulation](experiment.py)
uses these gate rates and the existing shutter, with the supplied
continuous scatter limit for the proposals. The [reader](reading.py)
separates the two-duration inference, the blind comparison and
the ten-filter source fit. [Duration checks](test_duration.py)
also use a closed two-path formula. With no Collider checkout the
four external checks skip.
