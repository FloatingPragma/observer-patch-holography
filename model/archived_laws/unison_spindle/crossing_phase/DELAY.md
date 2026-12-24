# How much must an arbitrary timing give up?

**2a · Observer measurements.** Before inspecting either panel's
new analyser outcomes, extend the [detector comparison](DETECTOR.md)
to every selected single hop in the new Spindle arm. Keep a
nonnegative four-way allocation of the ordinary low turn π/6
and the ordinary high total, but allow a different allocation
for every setting. Release even the agreement of the two ends.
Include mixtures on each allowed domain. Condition on the
ordinary reports and assume independent signs.

Test the lower limits 1/12, 1/6, 1/4, 1/2 and 3/4 of that low
turn on the link. Include every allocation at or above the
limit. Bound each plus probability on a simplex grid with
24 subdivisions and an analytic remainder for the gaps between
grid points. Use the same projection bet as in the paired
test against the permitted interval. Spend 0.001 per limit.
Report how many exceptions the evidence requires even if
those trials can have any allocation at all. The bound must
pay for the most favourable assignment of exceptions.
Do not apply these thresholds to the original analyser signs.

**2b · Shared events.** This question tests a minimum turn
for every journey in the panel. It supplies neither a spatial
chart nor a speed, and it requires the total to be calibrated.
The final OPH law is open.

## How the continuous bound works

The [calculation](delay.py) uses the hand calibration and
the second detector on every selected crossing. For a lower
limit $k/24$ take every quadruple of nonnegative integers
summing to 24 with the two link counts summing to at least
$k$. Scale by $h=(\pi/6)/24$.

For any allowed continuous point, round its cumulative counts
in order $B,D,A,C$ with a common uniform offset as in the
[interpolation proof](IDENTIFICATION.md). The sum of the
first two rounded counts still reaches $k$. Each angle error
is unbiased with variance at most $h^2/4$. The squared sum
of absolute errors has expectation at most $4h^2$. The
probability has second partials bounded by one, so the grid
extrema padded by $2h^2$ and the numerical allowance cover
the continuous point. They also cover mixtures.

Use the [projection bet](DETECTOR.md) with the ordinary
opening forecast. If a fraction $d_i$ of a setting's timing
distribution violates the tested minimum, its factor has
mean at most $1+c_i d_i$. Here $c_i$ is the greatest excess
of the factor's mean over one on the unrestricted simplex
envelope. Thus the product has log expectation at most
$\sum_i c_i d_i$ for conditionally independent signs. With
failure probability at most 0.001 the observed log product
minus $\log 1000$ bounds this weighted sum from below.
Spend exception weight on the largest costs first, up to one
at each read. This bounds $\sum_i d_i$ from below, including
nonintegral weights. The five bounds share a total allowance
of 0.005. This estimates a minimum amount of violation on
the selected settings. It cannot locate the individual
violations or prove a strictly positive delay.
