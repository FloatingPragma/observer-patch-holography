# When would an ordinary preparation fail to imitate the dial?

**Compare three equally spaced readings within one step.**
At full contrast, a particular two-frequency quantum clock
predicts a larger difference between two of its three sector
probabilities than any mixture in the [four-reader panel](README.md)
with the stated weights. The test works at an unknown initial
phase and with arbitrarily many whole turns between steps.

The mixtures use measurements on Level-Indexed Repair 0.1.
The proposed quantum clock, its free evolution and the
spacing of the samples are **supplied**. The law has yet
to produce these readings as a time sequence. The final law
remains open.

## 2a · What the sector alone admits

On the changed supply let b be the path bit read by 541 and
k the number routed to 539 by the two other payers. The
records give sector \(j=k+b\bmod 3\). Suppose the observer
keeps only sector probabilities \(s_j\), the frequencies
\(h_j=P(k=j)\) and \(p=P(b=1)\). Allow arbitrary correlations
between the path and the two routing choices. Write
\(q_j=P(b=1,k=j)\). All subscripts below are cyclic.

$$
 s_j=h_j-q_j+q_{j-1},\qquad
 q_j=\frac{p+(s_{j+1}-h_{j+1})-(s_j-h_j)}{3}.
$$

The second identity follows by differencing and using
\(\sum q_j=p\). Thus a mixture exists exactly when
\(0\le q_j\le h_j\) for each j. Assign \(h_j-q_j\) to A and
\(q_j\) to B. Within the middle class, split both weights
equally over its two routings. This preserves the chosen
joint distribution of the two apparatus settings.

For a **fixed finite panel** of N equally counted trials,
also require \(Nq_j\) integral. This assumes the supplied
marginal counts and sector counts are integral and permits
any split of paths within each routing class. Fixed integer
totals for the two middle routings still fit by filling one
and then the other. For instance with six trials, one, two
and three sector hits fit the probability test at equal
path weights and uniform k. They fail the integral test.
This comparison requires counts on those same trials.

### Six exact imitations

Take \(h_j=1/3\), \(p=1/2\). The probability test reduces to

$$
 \max s_j-\min s_j\le 1/2.
$$

Use the [Fourier dial](../../source_cone_geometry/arrivals/reciprocity/replies/pulses/echoes/MODULAR.md)
as a comparator. In its energy basis prepare
\((1,e^{i\theta},0)/\sqrt2\) and read the Fourier positions
\((1,e^{2\pi i j/3},e^{4\pi i j/3})/\sqrt3\). This choice of
two levels and operation is a hypothesis. Squared overlaps
give the following formula with V = 1. Mixing in uniform
responses allows a contrast \(0\le V\le1\).

$$
 s_j(\theta)=\frac{1+V\cos(\theta-2\pi j/3)}{3}.
$$

For every whole or half step from phase zero the full-contrast
prediction is a cyclic permutation of (2/3, 1/6, 1/6) or
(1/2, 1/2, 0). All six fit. For the two displayed orders take
q equal to (0, 1/6, 1/3) and (1/6, 0, 1/3) respectively.
The [reader](observe.py) uses the formula for q, then mixes the
actual sector readings at each priority and checks all six
answers with rational arithmetic. The same marginal weights
work throughout. Each imitation changes the joint preparation.

### Why use thirds?

Suppose a step advances the phase by \(\pm2\pi/3+2\pi w\)
for a fixed integer w, at constant rate. The difference
between the largest and smallest probabilities is

$$
 D(\theta)=\frac{V}{\sqrt3}\cos d,
 \qquad d=\operatorname{dist}(\theta,\pi/6+(\pi/3)\mathbb Z).
$$

Indeed the three pairwise differences are sinusoids with
amplitude \(V/\sqrt3\), and their absolute peaks alternate
every \(\pi/3\). At fractions 0, 1/3 and 2/3 of the step
the phase modulo \(\pi/3\) visits three equally spaced
points. In units of \(\pi/9\) the increment is
\(\pm2+6w\), never zero modulo three. Whatever the initial
phase, some sample is within \(\pi/18\) of a peak. Therefore

$$
 \max_{\rm samples}D\ \ge\ V\cos(\pi/18)/\sqrt3.
$$

This guarantee is sharp. Starting at phase zero attains
it. No three chosen phases can improve the worst case over
unknown origin. Three points on this circle leave a gap
of at least one third of its circumference. Put a peak at
the gap's midpoint by changing the origin.

At V = 1 the lower bound is about 0.569. A test at just
a quarter step from zero can miss the effect. For w = 1
the quarter step advances the phase by \(2\pi/3\) in
the positive orientation. It still fits the preparation test.

## 2b · Calibration and error

Assume \(|p-1/2|\le d_b\), \(|h_j-1/3|\le d_k\) at each
sample. From \(0\le q_j\le h_j\), each cyclic difference
\(s_{j+1}-s_j\) lies between \(h_{j+1}-h_j-p\) and
\(1+h_j-h_{j-1}-p\). Hence the preparation spread is at most
\(1/2+d_b+2d_k\). Moving a probability mass e between bins
can change the spread by at most 2e. For the two predictions
to be disjoint, allow the **sum** of their total variation
error budgets to be e. For phase errors at most a radians,
a sufficient test when \(0\le a\le\pi/6-\pi/18\) is

$$
 V\cos(\pi/18+a)/\sqrt3>1/2+d_b+2d_k+2e .
$$

Write the phase advance per step as \(2\pi N/3\), with N an
integer indivisible by three. If the second and third dates
are within δ of the intended fractions of a step after the
first, one may take \(a=2\pi |N|\delta/3\). This timing
dependence is sharp up to \(a=\pi/9\). Start at phase zero
and move the two other samples towards zero modulo \(\pi/3\)
by a. At \(\delta=1/(6|N|)\) all three readings can tie
the preparation bound at full contrast.

At full contrast with exact weights and spacing this permits
e = 0.03. It is a deterministic tolerance. Sampling uncertainty
would have to be included. If w is unbounded, no positive
time tolerance alone guarantees a small phase error. It
takes a frequency bound or direct control of phase.

On the present openings the comparison with 527, 535 and
541 already fixes the sector trial by trial. The actual
payer record at 539 itself reveals b. The proposed phase
test concerns an instrument that leaves no such jointly
readable path record. If the weights come from other trials,
their transfer to the test is a premise. A violation would
exclude this specified family of correlated preparations.
A different dial response or other unmeasured settings
would need separate tests.
