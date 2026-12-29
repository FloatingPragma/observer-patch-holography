# Can an observer date a signal from the incoming values?

**Signed returns v0.1 · 2a and 2b.** A prepared wave in the
[extra reports](README.md) provides a clock for completed comparisons.
An observer reads the signal and the references in the same triple.
The experiment assumes one regular chart, a known opening pattern and a
specified sector for the launch. The final OPH law remains open.

## Two frequencies in one reading

Use the [verified chart](FIELD.md) with centre $(0,0)$ and steps
$(1,0),(0,1),(1,-1)$ and their negatives. At each author $(i,j)$ add
two integers. The colour is 2 when $i-j$ is divisible by three and
$-1$ otherwise. The stripe is $(-1)^i$. Start at zero outside the chart.
The service transmits only a single signed value on a payment.

Each author has three neighbours of each other colour. Four neighbours
have the opposite stripe. The two patterns therefore have eigenvalues
9 and 8 for the local six-neighbour Laplacian. This calculation applies
through the last comparison whose dependence stays inside the disk.
The amplitudes satisfy

$$
 u_{n+1}=2c u_n-u_{n-1},\qquad u_{-1}=u_0=1,\qquad
 c\in\{1/2,5/9\}.
$$

Each listening triangle around the centre sees one of each colour.
Summing the three inputs leaves the stripe amplitude up to the known
sign of the stripe sum. Subtract this amplitude from the centre report
and divide by two to recover the colour amplitude. These are measurements
of a prepared pattern. The service never receives an angle or frequency.

## Recover a separation without counting the intervening reports

Keep two consecutive amplitudes $(a,b)$ and a second pair $(p,q)$.
For each frequency the [reader](phase.py) computes

$$
 \frac{(ap+bq-c(aq+bp),\ bp-aq)}{2(1-c)} .
$$

At separation $d$ the result is
$(\cos d\theta,\sin(d\theta)/\sin\theta)$ with $\cos\theta=c$.
Indeed $a^2+b^2-2cab=2(1-c)$ by the initial pair and the recurrence.
The displayed pair starts at $(1,0)$ and advances by the angle addition
rule. The reader sees neither credit stamps nor the number of skipped
pairs. It checks all possible separations from zero through the chart
radius less two.

Colour repeats at six. Stripe has no exact positive integer period.
Otherwise $2\cos\theta=10/9$ would be a rational algebraic integer,
as the sum of a root of unity and its inverse. The second frequency alone
therefore suffices in exact arithmetic. Neither statement gives unbounded
resolution on a finite detector.

With rounding to the nearest $1/64$, amplitude errors are at most
$2/128$ and $3/128$. Normalize the quadratic form above by $2(1-c)$.
In this norm a pair with component errors at most $e$ moves by at most
$e\sqrt{(1+c)/(1-c)}\le3/64$. The two outputs are the inner product
and oriented area in these coordinates when the second is multiplied
by $\sin\theta$. Their combined error in Euclidean norm is at most
$2(3/64)+(3/64)^2<1/10$ by expanding the complex product. Taking the
larger distance across the two frequencies, [exact arithmetic](phase.py)
checks that the predictions for distinct separations through eight
are more than $1/5$ apart.

Listener 1011 completes its first three triples at credits 3, 6, 9 with
stock four and 4, 9, 16 with stock two at ordinary priority. Its phase
readings agree. The two frequencies share the same service. An independent
rate along a moving observer history remains open.

## Predict a third listener

Add one pulse of sign $\sigma=\pm1$ at $(-a,-b)$, with positive
integers $a,b$ and $3\le r=a+b\le8$. Enrol only $r$ strictly below
the chart radius. The two early listeners read $(0,-1)$ and $(-1,0)$.
The late listener reads the centre. Each uses its other two inputs as
references. At the first affected comparison those two are outside the
pulse front. The [detector](flight.py) solves their two linear equations
for the colour and stripe, then subtracts the background from the third
input. It dates the first excess using the opening pair and the pair ending
at that excess.

A shortest route contributes $1/9$ per step. No term involving a previous
central reading can reach a fresh site this early. Counting orders of
the two axial steps gives the two excesses at $t=r-1$,

$$
 X=\sigma {t\choose a}/9^t,\qquad
 Y=\sigma {t\choose a-1}/9^t .
$$

Thus $a=rY/(X+Y)$. Check both integer numerators against the single-pulse
prediction. Before reading the third detector, predict its first excess
as $(X+Y)/9$ at comparison $r$. The sites tested are $(a,b)=(2,1),(1,3)$
and, where the chart permits, $(3,5),(5,3)$, each with both signs.
The pulse-free reference gives no launch.

At step $2^{-26}$ each rounded input has error at most $2^{-27}$.
[Checking the inverse matrices](test_signed_returns.py) bounds the
residual error by six times this. This is less than half a unit after
multiplication by $9^t$ for $t\le7$. The third reading is checked in
its original units with the same absolute tolerance. The detector
precision is supplied. Forgetting the balances spoils this phase
calibration. Even the forgetful rule passes a perturbation along shortest
routes, so first arrival alone cannot establish the wave equation.

## When three pulses look like one

On shell $r=8$ write $s_a$ for the launch at $(-a,a-8)$, $1\le a\le7$.
One positive pulse at $a=3$ and the combination $+1,+1,-1$ at
$a=2,5,6$ both give front numerators 35, 21 and 56. The
[direct test](sector.py) checks identical signed input histories through
those fronts at the three readers, including the credit stamps.
The triangle facing the centre at $(0,-3)$ reads $10/9^5$ versus
$11/9^5$. Its listener is 1005 on Level 4 and 1251 on bounded 202.
Both runs use stock two and reverse priority.

For arbitrary integer strengths confined to these seven sites, seven
listeners suffice. At $(-j,j-6)$ for $0\le j\le6$ multiply the
comparison-two residual by 81 and round to an integer. The two reference
contacts lie farther from the source line. The resulting integer is

$$
 y_j=s_j+2s_{j+1}+s_{j+2},\qquad s_0=s_8=0 .
$$

The homogeneous recurrence has solutions $(-1)^j(A+Bj)$, so the two
endpoints force the kernel to vanish. This remains a finite-aperture test.
On shell five the three-step coefficients are $1,3,3,1$. They annihilate
$s_a=(-1)^a a(8-a)$. Summing adjacent outputs gives the next inner
shell's front numerators, so even all first fronts through shell five
leave this alternative. Later readings and different preparations are
separate experiments.
