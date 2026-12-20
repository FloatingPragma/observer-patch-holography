# How much gain variation can the measurement tolerate?

Use the same [calibrated comparison](CALIBRATION.md) of Unison
Spindle and Unison Loom. The final law remains open. This is a
sensitivity analysis after observing the main estimates. Keep
the original tests and every reading.

## 2a · Observer measurements

Allow each station in each preparation an unknown correction
to the held electric measurement. It can change between intervals.
Require a fixed bound on its fractional size, conditional on the
measurement settings and selection instrument. The correction must
be independent of the held errors under that conditioning.

Use 0, 1, 2, 5 and 10 percent. Construct a conservative interval
for each common corrected response and test the order as before.
Keep the equal controls and both choices of selecting instrument.
No duration or count is given to the reader. These are nested
checks on the same records.

### Why the bound works

Let $x_i,y_i$ be the held electric change and mean force after
projection. Keep the notation $X,Y,W,m,z$ of the [absolute
measurement](CALIBRATION.md). Suppose the true conditional
means satisfy $h_i E x_i=b E y_i$ with $|h_i-1|\le\epsilon$.
The conditional variance of $\sum_i(h_i x_i-b y_i)$ is at
most $6m(1+\epsilon)^2+b^2W$. Let $D=\epsilon\sum_i|x_i|$.
A necessary inequality on the same Gaussian coverage event is

$$
 |X-bY|\le D+z\sqrt{6m(1+\epsilon)^2+b^2W}.
$$

The term $D$ follows by the triangle inequality on the actual
readings. No independence of $D$ and the residual is required.
For a fixed true set of corrections, standardizing by the true
residual variance gives the same event at every bound that
includes those corrections. The larger bounds enlarge the sets.
The nominal exclusion risk for one such fixed truth is 0.0001
per interval under the assumed detector law.

For $Y>z\sqrt W$ both $bY$ plus and minus the square root
term including $z$ increase strictly with $b$. The smallest
permitted $b$ comes from the lower root with $X-D$, or zero
if $X\le D$. The largest comes from the upper root with $X+D$.
The [reader](exposure.py) keeps the entire nonnegative axis
for the sensitivity check if the monotonicity condition fails
or the measured impulse is nonpositive.

### Result

Of eight unequal comparisons, 8, 8, 7, 4 and 0 retain disjoint
intervals at the five bounds in order. With 2 percent corrections
the 2 then 8 comparison loses separation when the closing
instrument selects. With 5 percent only the 4 and 16 design
retains separation. All equal controls remain unresolved.
Losing separation here says how far this conservative calculation
goes. It does not show that the actual station gains vary.
The [test](test_results.py) reproduces the count from the
[measured sums](results.json).

## 2b · Shared geometry

The question is how much agreement of the meters the order
requires. A bound on their possible disagreement is an assumption
to test separately.
