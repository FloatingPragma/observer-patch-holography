# Predicting a later report from earlier contacts

**1 · Repair and 2a · observer measurements.** Homes 0 and N−1 compare
the [eight settlements](manifest.json) by active origin write. The
[reader](reader.py) reconstructs candidate link matrices and predicts
the detector means and sign probabilities. The link matrices are
model predictions. The tests use separately recorded outcomes.

## What enters

Apply the [24-write window](PLAN.md) including every shorter run. Use
the [received](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/unison_dwell/read.py) triangles, ordered partners,
opening loads, local transaction words and contrast
\(z=\sqrt{s}(\mathrm{lo}-\mathrm{hi})/2\), \(s=h=1/3\). The contrast
cancels the incoming electric component. In the ideal noise model it
is standard normal and independent of the opening average. Each sign
is used only as a read mask, itself checked against the words. The
reader uses no measured loop, closing reading, opening average, sign
value, private link, random seed or generator step.

The supplied ingredients include the three port settings and matrices,
clock phase, reset, lift, initial link, charge unit, action, detector
normalization and noise. The nonlinear predictions are conditional on
them. Local write number is the event index.

## Independent calculation

Rebuild the seam addresses by sorting shared corner pairs and orient
each from lower to higher home. Around a corner start at the least
incident home and visit its smaller neighbour on that ring first.
For ordered traversal matrices \(R_1,\ldots,R_m\), each link or its
adjoint, form \(W=R_m\cdots R_1\). At the opening of a write predict the
real and imaginary traces of the three and two blocks, in that order.
Only the first opening uses its fresh turns to initialize the links.

For slot k write \(W=B R_k A\) with A the earlier product and B the
later one. Under the right variation \(U\mapsto Ue^{tX}\), cycling
the trace gives the matrix multiplying X as \(ABR_k\) on a forward
traversal and \(-R_kAB\) in reverse. Sum these contributions with
weight \(6/m\), take the anti-Hermitian part and remove its common
trace. This gives the [Wilson gradient](ACTION.md) in the source
frame. Apply

\[
 E'=E+fY-h\nabla V,\qquad U'=U\exp(hE'),\qquad
 Y=i\,\mathrm{diag}(1/3,1/3,1/3,-1/2,-1/2),
\]

where f is the lower home's gain. The closing prediction is
\(\Im\operatorname{tr}_3 E'\). Evaluate the exponential by scaling
each generator to infinity norm at most 1/2, a Taylor polynomial of
degree 16 and repeated squaring. The scaled polynomial truncation
error is at most \(e^{1/2}2^{-17}/17!\). This local bound omits
roundoff, squaring and trajectory errors.

For the hands, peel the latest legal appointments from both ends
then reverse those layers. Start each write with the central phase,
apply the opposite local port turns and on a moving odd pair transport
the two turned rays through U and its inverse. Use the **opening**
link throughout that write. Read changed homes after all visits and
reset for either outcome. The force and source controls remove their
respective kicks. The carriage control still swaps hands but uses
identity transport. The opening control starts every link at identity.

Through the eight windows the largest home Frobenius residual of
outgoing E minus incoming transported E against the change in load
times Y was below \(9\times10^{-15}\). Removing the detector columns
and replacing signs by masks left forecasts identical. These are
checks on the calculation. The residual compares reconstructed
matrices and is distinct from a noisy Gauss reading.

## Supplementary test of both blocks

The central-only control keeps the opening and projects every
gradient to \(Y\,\Im\operatorname{tr}_3\nabla V\). Then links change
by central phases, so each block's absolute loop trace stays fixed.
Test a larger class allowing **any** fixed magnitude per ring, run
and block, with arbitrary phases. Endpoint frame changes conjugate
a loop and also leave these magnitudes fixed.

For block size n let y be the sum of squares of the two noisy
quadratures and p the full model's predicted squared magnitude before
noise. Centre p over writes **within each ring and run** to form w.
This is a contrast across a recorded window. It uses all its contact
inputs. Set \(S=\sum wy\), \(B=\sum w^2\). The full law predicts
\(E[S/B]=1\) and standard error
\(\sqrt{\sum w^2(36+12p)}/B\). The constant-magnitude alternative
predicts zero slope.

For fixed true squared magnitude \(m\le n^2\), independent Gaussian
errors of variance three per quadrature give \(E[y]=m+6\). Gaussian
integration gives the log moment of \(d(y-m-6)\) as

\[
 L(d,m)=-\log(1-6d)-6d+\frac{6md^2}{1-6d}.
\]

Take \(d=w/150\). Since \(|w|\le9\), the denominator is positive.
The bound increases with m. The unknown mean cancels under centering,
so \(\log e=S/150-\sum L(d,n^2)\) yields a nonnegative statistic e
with conditional expectation at most one under the whole null class.
This uses independent detector errors given the contrast and load
design. That design determines the stop without consulting the loop
channels. A fixed test at level \(\alpha\) rejects above
\(\log(1/\alpha)\). The six entries would use \(\log120\) for a
5% family bound. This supplementary comparison was developed after
the plan. The bound concerns this menu and calibration only.

| Panel | Three-block slope ± SE | log e | Two-block slope ± SE | log e |
|---|---:|---:|---:|---:|
| L1 | 0.901 ± 0.104 | 23.83 | 1.101 ± 0.151 | 14.32 |
| L2 | 1.014 ± 0.041 | 195.66 | 1.005 ± 0.059 | 83.51 |
| L2 without L2-6093 | 1.024 ± 0.047 | 151.04 | 0.950 ± 0.067 | 59.24 |

Both block magnitudes vary in the direction predicted by the
reconstruction. One short run, L1-7092, gives log e of −0.07 for
the two-block test alone. The aggregate comparison excludes pure
rephasing with fixed block magnitudes on these calibrated detectors.
Other interactions and scalar generators of the same reports remain
possible. A change in detector calibration could also change the
inference. This comparison alone does not locate the source.

Run the [calculation](radial.py) and the [decoder](test_loom_reader.py)
and [moment](test_radial.py) checks from the repository root.

~~~sh
python -B -m model.candidate_laws.unison_loom.radial
python -B -m pytest -q model/candidate_laws/unison_loom/test_loom_reader.py model/candidate_laws/unison_loom/test_radial.py
~~~
