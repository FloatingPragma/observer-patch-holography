# Does the departure from 0 have a readable field response?

**1 · Single preparation.** On the complete ordinary L3
settlement 1020040 use [passage G](../transit/CARRIERS.md)
and its first outward transfer, edge 0 to 3 at write 562.
The sign went on to home 2 before close. The same edge held
the double at 0 on write 561. Its words, the previous electric
comparisons and the five-station results are known. Fix this
comparison before reconstructing any response. Use receiver
0 at seal and check receiver 1279 independently. Count a
single active origin label as $\pi/(6\log 3)$ on its
reference. Aligned labels are a calibration choice.

**2a · Predict observations.** Supply only the first opening
differences, the recorded geometry and signed transaction
words through the preceding close. Initialize the predictor
by the prescribed first turns and zero electric opening.
Use the full nonlinear Loom update in Shuttle. No seed,
simulator buffers, subsequent opening values or measured
loop traces are inputs. Score actual later opening means and
the four real loop reports at each corner. These are sequential
predictions conditional on the preceding transfers, available
on replay of the sealed record. Neither a forecast of those
transfers nor a direct reading of other homes during repair.

Compare to three predictors, setting the field contribution
of just this one transfer to zero, advancing it one label,
or delaying it one label. No other current changes. These
are alternative response models given the same words.
They do not describe other legal settlements. All target
readings must come from the actual settlement. Use the native
update order and separately check with an independent matrix
exponential, loop evaluation and initialization. Compare
the two unmodified predictions with the actual meters before
interpreting any difference. Report loss of numerical agreement.
Use the solver-independent interpretation only where the
two implementations agree to within 0.1 combined meter error
in Euclidean norm on the comparisons in question.

**2b · Time and support.** Count corner graph hops from the
two incident corners, with edges sharing the smaller of the
two distances. These are instrument groups on the screen.
Use rings 0, 1, 2–3, 4–7, 8–11 and 12 or more. Include
separate tests at home 0 on just its three edges and three
corners. Use successive windows of delays 1–4, 5–8, 9–16,
17–32, 33–64, 65–128, 129–188 after 562. Check the exact
one-ring-per-write support bound separately. A sensor later
than the earliest possible influence can still be too noisy.
No fitted spatial distances.

For each competitor and window let $d$ be the native forecast
minus the competitor, $y$ the observed vector and $p$ the
native forecast, counting each scalar once with error variance
3. Test the two projections of $y-p$ and $y-p+d$ along $d$,
in units $\sqrt3\|d\|$. Report $\|d\|/\sqrt3$ and the residual
power of the full forecast. Test each instrument separately.
For 7 sensor groups × 7 windows × 2 instruments × 2 numerical
methods use six projections and one two-sided chi-square check,
1,372 tests at family error 0.01. Skip zero directions and
empty groups. The target errors are independent under the
instrument calibration conditional on the route and first
differences. Keep every failure. The controls test which
conditional response distinguishes readings, not the total
causal effect of redirecting a charge. Timing differences
need an additional argument to become physical ranges.
