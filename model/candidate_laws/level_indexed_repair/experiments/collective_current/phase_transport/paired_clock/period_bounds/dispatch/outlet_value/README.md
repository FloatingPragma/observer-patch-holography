# Can the six bills measure a conserved energy?

**2a · Two bounded Level 202 mountings.** Four of six jobs are always
paid from deposits. The [two bill readings](../../../../../../particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/bills/README.md)
still vary. Could fixed differences in what deposits are worth explain
those readings if N, W, P and Z all receive the same value per grant?
**Neither signal passes that test across the two grant orders.**

## What conservation requires

For a real additive account of local stock and ready door, conserved on
every ordinary transfer, one common collector forces every stock price
to agree. See the [classification and assumptions](../../../../../../particle_identification/charge/CLASSIFICATION.md).
That total assigns four grant units to every set of deposits.

Allow a larger family. Stop at the six buyer outlets and give each
deposit a separate price q in the order W1, W2, P1, P2, Z1, Z2. Count
the four workers’ ready-door corrections as well. If h is a worker’s
stock price, sending to a destination of price v changes that worker’s
door correction by h−v. A full turn restores the door, so

    3 h_N = h_W + h_P + h_Z
    3 h_X = h_N + q_X1 + q_X2     for X = W, P, Z.

These equations also suffice, by accumulating the three corrections
around each worker’s turn. With all four grant prices normalized to one
the only possibilities are q = (1+w,1−w,1+p,1−p,1+z,1−z). The outlet
bill alone can vary because a change in a worker’s door value can
compensate it. This comparison concerns the four-grant deposit stage.
The job purchases, parked payments and restoration grants belong to the
supplied apparatus.

## A bound on every mixture

For the nine answer pairs (A,B) let H have one row of three differences
between deposits in each buyer pair. The bill less four is H times
(w,p,z). Multiply the centred sum of squares by nine to obtain the
quadratic form E. Do the same after averaging over B at each A to get F.
By the [measured transition table](../../../../../../particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/MODES.md),
the fraction f = F/E determines the centred product at lag k,

    f (7/16)^k + (1−f) (1/16)^k.

One lag is 19 N receipts. The [checker](check.py) verifies that E is
positive definite and gives these determinants for the form matrices.
Thus f is at most the largest root in each row, by diagonalizing F
in the E inner product. Scaling a direction down keeps all prices
positive and preserves f.

| First grants | det(tE−F) | Largest f | W pair needs | Z2 needs |
|---|---|---|---|---|
| PNNW | 216t(171t²−50t+3) | (25+4√7)/171 | 1 | 0 |
| NNNN | 216t(21t−1)² | 1/21 | 1 | 2/5 |

A fixed price can imitate the fast signal in the first order. Its only
nonconstant direction is w=p, z=0, since zero is a simple root there.
With that same price the grouped order gives **43/592 and 85/9472** at
lags one and two. Buyer 33358340 instead gives **17/80 and 101/1280**.
Even retuning within the equal-grant family misses this mixture.

## Which unequal prices could pass?

Allow arbitrary worker values. In units of h_N write the three pairs
as 1+a±w, 1+b±p, 1−a−b±z. Thus h_W=1+a/3 and h_P=1+b/3. Subtract four
from the first bill. Each row holds A fixed and varies B.

| PNNW | B=0 | B=1 | B=2 |
|---|---|---|---|
| A=0 | a+p−z | a−p+z | a+p+z |
| A=1 | b+w+z | b−w+z | b+w−z |
| A=2 | a+p−z | 2(a+b) | 2(a+b) |

A pure slow signal requires equality within each row, so p=z=w=0 and
a+2b=0. A pure fast signal requires equal row means, so w=p+3(a−b) and
z=a+2b. For this latter family the grouped bills give

    (23/6)(2E−5F) = (23p+32a−44b)² + 8(217a²−545ab+310b²).

Buyer 33358340 needs the left side to vanish. Hence W and P must both
cost more than N or both cost less. Opposite signs or a zero would
force a=b=p=0 and erase the signal. Two weaker funding assumptions
than equal worker prices already rule out the observed 2/5.

* If a P grant costs the same as an N grant, b=0. Then E−6F =
  62(p+2a)² and f is at most 1/6.
* If PNNW costs the same as NNNN, a+b=0. Then E−36F = 2(p−20a)² and
  f is at most **1/36**. Prices (57,5,49,9,29,31) attain the bound.
  The grouped products on the observed bills are 7/96 and 7/768.

Both conditions also rule out a nonconstant pure slow signal on PNNW.

## Control and limit

If the first four grants may cost different totals, each detector
separately admits a fixed positive pricing across both orders. The
following outlet prices add a constant four to that detector’s bill.

| Detector | Outlet prices | Implied grant prices at N, W, P, Z |
|---|---|---|
| W’s two buyers | 2,2,1,1,1,1 | 4/3,16/9,10/9,10/9 |
| Z’s second buyer | 1,1,1,1,1,2 | 7/6,19/18,19/18,25/18 |

These are different valuations of the same measurements. A physical
energy calibration would need an independent reason to choose a value
and a test on a released system. The bound leaves correlations between
several observers and other kinds of energy reading open.

Run `python3 -IBS check.py`. It rechecks the signed purchase books,
then scores all 9,224 six-job inquiries on both orders and mounts,
using 2,304 starting positions per run for the two lag products.
