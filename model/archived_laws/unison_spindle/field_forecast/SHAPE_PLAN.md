# Can a change of strength alone explain what arrives?

**2a · Observer measurements.** Use the [reserved panel](PANEL.md)
of Unison Spindle and Loom, still in verification. This
additional plan precedes access to the results. The earlier
384 pairs informed the choice of shells, filters, shifts and
tests. The final law has not been found.

Use the 92 sending contacts of the [two-step test](SIGNS_PLAN.md)
unchanged. For each of d = 1, 2 take all corners whose
minimum distance to those contacts is exactly d, and all
contacts with both ends in that set. Use the same kernels,
opening settings, outcome definitions and twelve-report
requirement as in that test. The outer set reproduces the
two-step test. Apply the one-step weights and the early
controls also to this new inner set. Allow 0.001 per new
test, 0.004 in total. Require the controls to pass before
interpreting the corresponding response.

## Can one waveform carry all dependence on the signs?

For one detector type suppose that changing the eligible
opening signs contributes one common twelve-report waveform
at these receivers. Its amplitude may vary with all the signs,
place and preparation. Allow any background independent of
those signs. Treat the waveform as fixed given the other
randomness. Test each detector separately.

Use the following two time filters per detector, chosen from
rounded pilot responses in detector error units.

| Meter | Filter | Coefficients in report order starting at zero |
| --- | --- | --- |
| Loop | 1 | 1.2 5.3 9.1 6.9 −2.8 −5.7 −10.4 −7.2 −4 2 5.5 5.8 |
| Loop | 2 | −0.5 −0.3 1.3 3.3 0.5 4 1.3 −2.4 −4 −4.9 −3.6 −1.5 |
| Electric | 1 | 0.6 1.5 5.2 6 6.2 3.5 −0.7 −2.1 −4 −2.7 0.8 2.9 |
| Electric | 2 | 0.3 −0.7 −2.5 0.3 1.1 3.7 4.3 2.2 2.1 −0.7 −3.6 −1.6 |

For shell d replace the time weights in the sign test with
each filter in turn, giving one two-vector v per sign. Let
s_d be their sum and G_d the sum of their outer products.
For each t = 2^(k/8), k = −48 through 47, take the smaller
generalized eigenvalue of

    (t s₁ s₁ᵀ + s₂ s₂ᵀ, t G₁ + G₂).

Use the largest such value L, with any singular denominator
leaving the test unresolved. The upper bound is
min(1, 4 exp(−L/2)). Allow 0.004 on each detector.

**Why this can reject a single waveform.** There would be
a fixed unit combination q of the filters annihilating the
waveform. Each projected vector qᵀv is then a fair sign
times a fixed number. The same signs may occur on both
shells. For every t the quotient on q is bounded by the
larger of the two squared sign statistics on q. So is L,
even after choosing t. A union bound over the two shells
and both tails proves the stated allowance. It needs no
search penalty over q. If one denominator on q vanishes,
the corresponding numerator also vanishes and the other
shell gives the bound.

## Which integer shifts survive on the measured profiles?

Here the question concerns the actual pooled profiles,
including any contributions of the background on this panel.
Condition on all opening contrasts and transfers. Evaluate
the same spatial predictions separately at indices 0 to 10.
At each index take the inner product of all predictions
and outcomes divided by the norm of the predictions and
the detector standard deviation. Use variance 39/25 for
the loop combination and 3/2 for the electric average.
The last index 11 would have only one electric reading.
Leave it out on both meters.

For each shift h from −4 to 4 pair the inner row at index i
with the outer at i+h wherever both are available. Test if
the two mean rows are proportional, allowing either sign.
The rows use disjoint detector addresses. Each has unit
noise covariance, including across times. If the mean has
rank at most one, a fixed unit combination has zero mean.
Its squared length has a chi-square law on 11−|h| degrees
and bounds the smaller squared singular value from above.
Use this upper tail with allowance 0.0008 on each of the
18 tests. A zero prediction norm gives no decision.

The three plans together spend at most
0.0166 + 0.006 + 0.004 + 0.008 + 0.0144 = 0.049.
Keep both detectors separate. Report the surviving shifts
for each and their intersection, including an empty set.

**2b · Scope.** A surviving shift need not be a transit
delay. This compares two readings at different addresses,
with active labels and supplied geometry. A claim about
physical travel needs matched signals, the local clock
calibration, the response of the apparatus and a test of
a competing surface description.
