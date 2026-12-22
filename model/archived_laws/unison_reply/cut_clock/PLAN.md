# Can the travelling clock distinguish work from the sign of the current?

## 1 · An isolated source and a crossing

Use the full [Reply law](../law.py) on 20 homes. No changes to the
transition, activation, consent, delivery or memory. Change only
allowed inputs. This controlled experiment asks about a possible
response. Its frequency on ordinary starts is a different question.

Put 0, 1, 2, 3, 4, 5, 6 and 15 inside a cut. All six crossing
edges form a matching. For polarity s in {−1,0,1} give their inside
ends loads 1−s and their outside ends 1+s. Put a vacancy at 1 and
a double at 18. Give all other homes one. Give the highest ballot to
8 and proceed down this list in descending order

~~~text
8 10 2 4 5 6 19 16 9 7 15 1 3 0 14 11 18 17 12 13
~~~

This puts each cut contact first at both ends. Hold 1 and 18
through k=2,3,8 active writes. On write n=k+1 release the vacancy
along 1–2–9 to cancel against 18. Give the winning offer to 1
and then 2 on the two movement edges. Keep 18 the winner on its
other contacts. On edges with only one endpoint in {1,2,9}, keep
a vacancy there on the release by giving the other side the win,
except the final 9–18 encounter. Preserve the original sign on all
unspecified offers. On hold writes let 1 lose each offer.

Use seed 2021507. This is the first seed from 2020001 upward
with raw closing errors below −1 on 1–2 and above 1/2 on 9–18
on writes 2,3,8 after consuming the original labels and permutation.
These are conditions on input noise. They allow 1–2 before 2–9
before 9–18 with quiet links. Never set the priority or a meter
answer. Keep all means and other errors. Supply contrast magnitudes
$|\mathrm{lo}-\mathrm{hi}|/\sqrt{12}=2\pi$ for quiet rotations,
except the final 9–18 analyser, which has magnitude 2π or π.
These are ideal experimental settings. Read the hands after the law
has processed every contact. Use initial relative phases at 1 of
0, π/2, π, 3π/2. Pulse 1 has no other preparation change.
The origin interval is π/(6 ln 3) per active write throughout.

**Changed background.** For k=2 also run the 2π analyser series
retaining all ordinary contrast magnitudes on every write except
the last, with the same winner conditions. Check path and order.
If the response is unmatched report it. Do not extend the run.

## 2a · Calibration and blinded comparison

Each setting runs to natural consent for every supplied draw.
Use the pinned Collider and the independent opposite service order.
Require matching active deliveries at 0, 19, 1, 2, 9 and 18.
Keep all stops. For each release check the hand at 1 had no prior
read, crossed only the specified two edges, and was read at 9.
Identify the terminal uniform from the actual mask. Expect reads
at 1, 2, 9 and 18 on release, and the ordered index of 9 is two.
Do not infer its draw position by matching with another polarity.

At each setting supply eight successive binary subdivisions of
the detector uniform on [0,1]. Start with 1/2. If and only if the
recorded sign at 9 is positive replace the lower bound by the probe,
otherwise replace the upper bound. Run a new sphere for each probe.
The reader uses no predicted probability for these choices. Check
threshold isolation, identical preceding readings within setting and
the observed outcome on the new run. If the expected mask or stop
fails retain the full run and mark the setting unusable. These
are controlled bounds on the response law, not independent shots.
Repeat each quiet setting at k=8 four times with independent fresh
hand draws from NumPy default_rng([2021507,20261220,arm,index]).
Use arm in order s=−1,0,1 then analyser 2π,π then phase 0,1,2,3.
Score every trial. Compare likelihoods with no electric phase,
reversed electric phase, an omitted free turn and erased relative
phase. Report finite evidence and any missed controls.

## 2b · Fixed predictions

The first gain is the gradient s times the oriented boundary.
Predict zero other gains before release, identical loop readings,
closing and next opening shifts by s on each boundary edge and
zero elsewhere, in coordinates oriented inward. Test a reserve
edge 2–9 from the other five. Use $10^{-9}$ tolerance. The
[normalized action](../../unison_loom/ACTION.md#work-and-stability)
predicts an extra 1/2 unit of electric kinetic energy for each
nonzero polarity until release. The charge-even work per edge
on the first step is 1/12. Test the same work with the independent
endpoint impulse and the next opening. Include a single-record
noise estimate. The normalization, source identity and reset costs
require separate justification.

With ρ=(3+√5)/2 the two frequency gaps in units of the low rate
are ρ and ρ−1. Expect both phasors of the moving clock to multiply
by $\exp(-i s k\,5/18)$ relative to neutral. Compare the two low
durations n=3,4 and predict n=9 without estimating another rate.
Recover both gaps from the four phases and two analysers. Give
bounds from the binary subdivisions. Keep winding alternatives.
The polarity product with the neutral square removes the electric
phase. Test a common clock shift and a model using only one of
the two measured frequencies. An average of the probabilities
retains a cosine even for a pure electric phase. Check the
complex ratio in the changed background if the paths match.
These clocks measure the prescribed transfer in reference units.
They do not by themselves measure gravitational proper time.
