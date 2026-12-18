# Two detectors for the same opening question

**1 · Preparation and 2a · measurement.** [The two recipients](DELAYS.md)
can repeat this analysis after settlement from the same identified
reports. It asks what information the recorded readings carry when
part of the setting is hidden. It does not require an extra pulse
or a choice of emission time.

[Plan](DELAY_PLAN.md) · [Reader](delay_readings.py) · [Measured contrasts and stops](delay_readings.json)
· [Independent decoder](test_delay_readings.py) · [Second stage](delay_future.py)
· [Scores](delay_future.json)

## Keep two possible settings

Use the twelve corners of degree five on each received layout.
For each question choose one such corner and its five incident
seams. Apply the following to their first opening reports.

1. The difference \(z=(\mathrm{lo}-\mathrm{hi})/\sqrt{12}\)
   cancels the common electric mean. Under the [specified
   instrument](law.py) these differences are independent standard
   normals. For the standard normal distribution function \(\Phi\),
   \(u=2\Phi(|z|)-1\) is uniform. Set \(b=\lfloor2u\rfloor\).
2. Keep the signs, the bins of \(u-b/2\) of width \(2^{-40}\),
   and the exclusive or of each of the last four bits with the first.
   Each value of the first bit determines all five. The alternatives
   are equiprobable under the ideal law. Use the bin centres and
   invert \(\Phi\). Keep all other first opening contrasts.
3. The transactions depend on comparator signs and loads. The
   retained signs fix the same transactions. Later comparators
   cancel their common electric means as well. With the same
   later differences, the repair path and stop are unchanged.
   Use the recorded load gains through the report being read.
   Do not use the other masks to decode a question.

This is a conditional experiment. The bit is in the complete
record. The fair prior concerns the specified coarse disclosure
under the random preparation. A public random seed or the unmasked
report would give away the answer.

## Compare forecasts with outcomes

Assign each corner with a unique closest fivefold corner to that
group by graph distance. A seam belongs to a group if it touches
it and touches no other group. Each L2 group has 11 corners and
35 seams. Each L1 group has one corner and five seams. The loop
instrument uses four measured trace coordinates per corner. The
electric instrument uses the measured closing value per seam.

For each choice use the [calibrated reader](READER.md) and
[transport calculation](field_tag.py) to forecast the four means.
The [electric balance](BALANCE.md) gives the second forecast by
summing the seam gains less the predicted loop contribution
through that label. Neither meter supplies its outcomes to the
forecast. The forecast uses the law's port matrices, wiring,
initialization, force and noise calibration.

At label \(t\), stack one group's outcomes \(Y_t\) and forecasts
\(\mu_{0t},\mu_{1t}\). Let \(e_t\) be the unit vector along
\(\mu_{1t}-\mu_{0t}\), using the first coordinate if its norm is
at most \(10^{-10}\). Form

\[
 x_t=e_t\cdot(Y_t-(\mu_{0t}+\mu_{1t})/2)/\sqrt3,\qquad
 d_t=e_t\cdot(\mu_{1t}-\mu_{0t})/(2\sqrt3).
\]

Include every label, even before any response. Conditional on the
opening and transaction drive, the measurement noise has unit
variance in this projection. The two predicted means are
\(-d_t,+d_t\) up to binning error. On L2 the largest component
difference between the forecast at the recorded bit and a separate
unbinned calculation is below \(5.1\,10^{-7}\) for loops and
\(1.7\,10^{-7}\) for electric reports.

For window \(W\), decide at the first \(t\) for which

\[
 \max_{s=\pm1,\ 1\le k\le t}
 \left(s\sum_{\ell=k}^t x_\ell-(t-k+1)/2\right)
 \ge \log(40W).
\]

The winning sign gives the bit. For independent centred Gaussian
noise of variance one, exponentiating the score for a fixed sign
and start gives a mean-one martingale. Stopping at a crossing or
the window end bounds its crossing probability by \(1/(40W)\).
Summing over \(2W\) choices gives at most 5% for one noise sequence.
This does not bound errors across questions or the chance of
choosing the wrong bit in a signal. The alternative rule stops at
absolute log odds \(|\sum 2d_t x_t|\ge\log 19\). Both rules save
the signed decision label and zero for no decision.

## Checks on the instrument

* Before the distance from the affected corners permits a response,
  the two loop forecasts coincide. With the loop force removed,
  every link outside the changed opening has the same start and
  drive. Direct checks cover the first three writes.
* Subtracting the predicted mean for the disclosed answer leaves
  one L2 loop crossing and two electric crossings. The unbinned
  calculation gives the same noise decisions. Using \(d_t\) alone
  yields 552 loop and 363 electric crossings. **The loop forecasts
  alone recover the same adjacency.** The apparatus can explain
  the pattern. Measured detections test its predictions.
* A [second computation](test_delay_readings.py) reconstructs both
  alternatives using the connection update, compares both sets of
  means with the actual reports, enumerates starts directly and
  checks the odds by the difference in squared errors.

## Later signs

Train on the first two L2 histories. Use the frame from their loop
decisions. For each meter and question leave out one entire detector.
Through label 24 take the majority sign of the eleven decisions
with abstentions and use 25 for an undecided time. A tied vote
gives probability one half. Predict the omitted delay with the
mean, the two candidate three-direction frames or either screen
distance. For a screen, try each vertex as the unknown source.
Fit an intercept and a nonnegative slope against hop distance or
angle. Average the predicted delay for tied best fits.

For the two three-direction frames let \(U\pm V/\sqrt5\)
be the [Gram matrix](delay_rank.py). The full fit has
projection entries \(1/12+(U_{hj}\pm V_{hj}/\sqrt5)/4\).
Its diagonal is \(1/3\). On deleting detector h divide
the sum over the other eleven by \(1-1/3\), giving
\[
 \widehat t_h=\frac18\left[\sum_{j\ne h}(1+3U_{hj})t_j
       \ \pm\ \frac{3}{\sqrt5}\sum_{j\ne h}V_{hj}t_j\right].
\]
Keep both sums integral until the last step. A half-write
requires the second sum to vanish, so the half is exact.
Round the lag \(\ell-\widehat t_h\) to the nearest integer
with halves toward the larger integer. In the two bands
the same two loop and eight electric omissions land on
a half-write across the training and test histories.

For each method and meter tabulate how often the majority sign agrees
with a later contrast sign at each rounded lag.
Add one virtual hit and miss per observed lag. Fit a
nondecreasing probability by weighted least squares, with a floor of
one half. Interpolate between lags and extend by the endpoint values.
Use these fixed curves to forecast signs on the other two histories.
The later drive is needed to **measure** a later contrast. It stays
outside the probability forecast. The [tests](test_delay_chart.py)
alter the withheld decisions and future values to check separation.

**Uncertainty.** For one meter, group the twelve uses of a report
at a given detector, settlement and label. Conditional on settings
and earlier readings, errors are independent across these groups
under the specified instrument. For predicted probabilities \(p,q\)
the paired squared error gain has range at most \(2|p-q|\) per sign.
Sum these widths within each group to get \(r_h\). A one-sided
95% Hoeffding lower bound for the expected gain subtracts
\(\sqrt{\log(20)\sum_h r_h^2/2}/5760\) from its measured value.
Against a common delay the loop gain of 0.00387 gives −0.00192.

**Does direction matter at all?** Subtract the detector mean of the
prefix probabilities at each question and future label to get \(w\).
A common detector mean for the later measurement at each such
comparison cancels. For \(D^2=\sum_h(\sum_{i\in h}|w_i|)^2\)
the conditional variance of \(\sum w_i x_i\) is at most \(D^2\)
by the unit noise assumption, allowing arbitrary correlation within
a group. The Gaussian upper tail at \(z=\sum w_i x_i/D>0\) is
at most \(\exp(-z^2/2)\). For a common sign probability use
\(z=2\sum w_i 1[x_i>0]/D\) and the same bound by Hoeffding.

The slow directions give 7.13 for loops and 3.26 using signs alone.
The other band gives −0.36 on the continuous readings. Angle on the
screen gives 9.33. The slow directions give only 0.26 on the electric
readings. These are conditional diagnostics on a familiar archive.
The direction test followed inspection of the scores. It cannot
choose between screen and depth or measure variation across
independent populations of spheres.
