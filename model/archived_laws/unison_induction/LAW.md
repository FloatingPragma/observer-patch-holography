# Can the same carrier leave charge and show interference?

Unison Induction is an experimental law. The final law remains open.
[Measurements and replay](README.md) give the tests on complete spheres.

## 1 · Substrate

Use [Loom's field](../unison_loom/connection.py) and the [Spindle
turn](../unison_spindle/law.py). The opening supplies zero or one
excitation. At an ordinary opening it sits at 0 if that home has a
vacancy or double. Orient each link from the smaller home $a$ to $b$.
A lower endpoint contributes positively to the divergence $B$.

Choose a one dimensional character $\chi$ of the block unitary hand.
The determinant of the last two levels, the first three or all five
gives respectively $q=-1,+1,0$ under
$Y=i\,\mathrm{diag}(1/3,1/3,1/3,-1/2,-1/2)$.
The eigenvalues of Spindle's generator are $0,1,1,r,r$ with
$r=(3+\sqrt{5})/2$. Taking the determinant of its free step on
each block gives the lags

$$
\omega_-=(3+\sqrt5)\pi/6,\qquad
\omega_+=\pi/3,\qquad
\omega_0=(5+\sqrt5)\pi/6.
$$

These are supplied representations and a prescribed gate. No spin or
exchange experiment fixes a particle species here.

Each link carries an extra register $j\in\{-1,0,1\}$, initially zero.
The [gate](slot.py) first applies the character of the port pulse at
$a$ and its conjugate at $b$. On a vacancy or double it multiplies
by $e^{-i\omega}$ if the load stays and there is no strict repair.
The idle control omits this factor. For the link matrix $U$, pair

$$
|a,j\rangle \longleftrightarrow |b,j-q\rangle .
$$

The exchange $S$ has forward element $\chi(U)$ and reverse element
$\overline{\chi(U)}$. Use $S$ for a transfer of an odd spare unit,
$(I+iS)/\sqrt2$ when two vacancies or two doubles meet, and identity
otherwise. At the flux boundary leave an unpaired state in place.
On each pair $S=S^\dagger$ and $S^2=I$, so both gates preserve norm.
Disjoint contacts commute. Each report also multiplies every branch
by $\exp(i\sum_e j_e^2/6)$. The sign and coefficient are design
choices. The erased control measures the whole occupation basis
before each capture.

The classical field uses the ordinary load gains and loop force.
Write $c=\mathrm{Im}\,\mathrm{tr}_3 E$ for the central component.
An opening measures $c+j$ twice with independent Gaussian noise of
variance 6. A close measures the updated sum with variance 3. A joint
reading $x$ multiplies each branch by the square root of its Gaussian
likelihood, followed by normalization. Sampling a component of the
mixture generates the readings. Its index is discarded. Every amplitude
enters the update, including alternatives to the sampled component.
The background transport still uses $E$ alone.

A home that changed load and ends single tests for occupation. A hit
moves the excitation to a stationary deposit there. The recorded sign
is positive on a hit, negative on a miss and zero without a test. Relative
phases within an outcome survive. A hit promotes that home's unequal
contacts on the next report. The optional local request at 4 promotes
its second neighbour after a received double and two holds. The
[writer](law.py) commits the visits and detector settings with the
field readings, contacts and answers. [Recipients](records.py) check
the appointment rule, repeated readings, mirror contacts, stopping
decision, commitments and their own seals.

For occupation $n$ including deposits, and load $\ell$, subscripts
$s$ denote the opening. On each branch,

$$
Bj=q(n-n_s), \qquad B(c+j)=\ell-\ell_s+q(n-n_s).
$$

A forward crossing subtracts $q$ from $j$, the change at its lower
end. The gain term adds one unit of $c$ per unit of lower load gain
because $\mathrm{Im}\,\mathrm{tr}_3Y=1$. The central projection of
a corner force is a circulation. Cyclic shifts of a block product
preserve both traces and reversing the traversal changes the sign
of the projected force. Its two contributions at a home cancel.
Summing the identity over any region cancels all interior links.

Without the polarity controller the opening difference is independent
of both the mean and $j$. Its sign is fair and independent across
links conditional on the past. While both loads 0 and 2 remain, choose
a shortest path between opposite loads. Its interior is single.
Holding all other odd contacts and advancing one end by one link per
report forces a strict repair within the size of the graph, or another
strict repair occurs sooner. Each finite prescription has probability
bounded below by a positive constant on a fixed sphere. Repeated blocks
therefore remove a pair almost surely. Strict repairs cannot create a
pair. This proves almost sure load settlement for the ideal random rule.
It supplies neither a deterministic runtime bound nor a continuum limit.

## 2a · Observer measurements and effective quantum fields

### Charge and return

Write $C$ for a close and $O$ for the mean of the next offers.
At each measured link $(C+O)/2$ estimates $c+j$ with conditional
variance $3/2$. The controlled polarity changes preserve the mean.
After the split and first transfer both arms have left 0. Subtract
the measured outward sum from the load change at 0. The expected
answer is $q$ with variance $9/2$. At the two possible destinations
reverse the subtraction. These homes are nonadjacent and together
contain one excitation, so the variance is 9. The two cuts share links.

The [predictor](forecast.py) uses completed earlier reports and the
return opening offers. It rebuilds the classical links from the pulses
and recorded gains. It traces both paths through the visits. For branch
$A$ relative to $B$ let $d$ be the difference in holds and $\beta$
the signed pulse and transport angle including recombination. For every
link and earlier report put $y=(C+O)/2-c$. Then

$$
L=\sum (2y-j_A-j_B)(j_A-j_B)/3,\qquad
\rho=\sum(j_A^2-j_B^2)/6 .
$$

The first expression is the log likelihood ratio of the two Gaussian
histories. The two ways to deposit at 6 have the same splitter phase.
Squaring the sum of their amplitudes gives

$$
p=\tfrac12\left[1+V\cos(q\beta+\rho-d\omega)\right],
\qquad V=1/\cosh(L/2).
$$

If the final registers differ the two alternatives are orthogonal,
so use $V=0$. Erasure gives the same rule for separated paths.
Integrating the geometric mean of the two Gaussian densities gives
the control contrast $\exp[-\sum(j_A-j_B)^2/12]$ on retracing paths.

The [score](score.py) uses natural logarithms. A phase bin has half
width $\pi/16384$. The derivative of either answer probability is
bounded by $V|d|/2$. Enlarge every observed probability by that bound
times the half width to upper bound a whole bin likelihood. Retain
bins where the uniform grid mixture divided by the bound is at most
1,000. Under independent launches and the specified conditional model,
the likelihood ratio of the mixture to the true law has expectation
at most one. Excluding its true bin therefore has probability at most
0.001 for a fixed sign. The calculation uses numerical safety margins and lacks a
certified interval bound on rounding. The same releases check the sign with the
charge formula. The tests share data and give no joint error guarantee.

### Electric reading at home 15

Let $Y_{15}$ be the deposit. The load at 15 starts and ends each report
single. Its electric cut has mean $qY_{15}$ because the two branches
lead to distinct detector answers and neither later moves. Its first
variance is 9. Averaging seven independent noises conditional on the
deposit gives $9/7$. Before the answer the density is the corresponding
two-normal mixture with weight $p$.

The randomized extra pulse at 4 changes the relative phase by $\pi$
for a charged line, with no change to the polarity, opening mean or
initial links. It swaps $p$ and $1-p$. For electric value $Z$ and
variance $v$ set $t=q(p-1/2)(Z-q/2)/v$. Under the sharp null that
the independent fair assignment has no effect on $Z$, flipping the
assignment negates $t$ at fixed absolute value. Thus
$\exp(t)/\cosh(t)$ has mean one. The table gives sums of log factors
for the two overlapping experiments separately.

For the electric kinetic term, half the product $CO$ has conditional
mean $(c+j)^2/2$. At the first close on the link from 0 to 4, averaging
the equal branch weights gives $[c^2+(c-q)^2]/4$. Both alternatives
have $j=0$ on return. The link between 3 and 4 has zero gain in this
experiment. [The comparison](remote.py) includes the loop force on
both links. Across the four preparations and two successive changes
per link, all sixteen mean residuals were within 1.82 empirical
standard errors of zero. This tests one term in central units. It
leaves the source, pulse and reset work unmeasured.

## 2b · Emergent consensus universe

### What could weigh the carrier?

Even with interference, a common phase applied once per report to all
states in the occupied sector, deposits included, cancels out of all
pointer and capture probabilities. The opening never compares coherent
superpositions of different total occupation. An absolute energy offset
of that sector is therefore invisible to these measurements. The
interferometer fixes a relative hold phase modulo $2\pi$.

An independent weighing would need a calibrated energy exchange between
sectors or a dispersion and recoil comparison with an independent
clock, ruler, field share and scale. The [isolated experiment](isolated.py)
also rules out using sign reversal to produce that recoil along a
single forced route. A useful change would let the measured electric
field alter the crossing probabilities before a sharp deposit.
The map from local exposures to proper time, the particle identity,
depth and a source prediction for gravity all remain open.
