# How much phase does a local write carry?

**2a · Observer measurements.** In Unison Loom the recorded signs give
**0.52534 radians per local active write** on level 1. Freeze that
calibration. On level 2 it predicts the signs better than every fixed
turn applied once per sign, by at least 311 nats. This assumes one
common increment, the [contact dynamics](READER.md) and the sign
instrument. The fit uses neither the declared turn nor a distance.

**2b · Agreement.** Receivers 0 and 79 on level 1, or 0 and 319 on
level 2, can repeat the calculation on their matching deliveries. The
time labels below count three appointments at the home where a hand
starts each write. The computation uses their recorded order. It
requires no elapsed time for a scheduler step. Sparse signs leave large
uncertainty in comparisons between individual homes. Loom remains a
candidate. The final law is open.

[Calculation](clock_fit.py) · [Estimates and intervals](clock_fit.json)
· [Checks](test_clock_fit.py) · [Fixed-turn comparisons](HAND_CLOCK.md)

## One interval at home 0

In L2-6093, the hand from 0 reaches 48 on local write 7 and the
receiver there records plus. Home 0 resets. The next sign for an
outgoing hand from 0 is plus at 64 on write 12. The difference is five
local writes. With the common calibration the predicted accumulated
phase is 2.627 radians. The level 2 confidence set below gives 2.54 to
2.73 radians for this five-write span, assuming equal increments and no
extra turns. Both signs come from the [same delivery](manifest.json).
The phase is inferred from the pooled calibration. Two plus signs
alone do not measure that interval. The JSON lists the four histories
separately as [origin write, final home, age, plus bit] for home 0.

## Recover the sign law without a clock setting

Use the [same eight complete settlements](RESULTS.md) through the
earlier of local write 24 and the stop. This is the existing numerical
forecast window for the link calculation. The analysis is retrospective
and reuses recordings. The two levels supply separate signs. No histories
are joined into one clock.

Reconstruct link turns from the opening differences and transactions.
Track the hands through the recorded appointments in each write. A
crossing changes the load at **both** ends. Both homes therefore read
and reset at the end of that write. A hand can cross several times in
that write. In the preceding silent writes it stayed at its origin.
Every sign has one origin \(i\) and one age \(a\), counting the writes
since the previous reset there or the preparation, through the current
write. The sign analyser belongs to the final home.

Loom acts on two blocks of three and two components. Contact and
transport matrices preserve the blocks. A scalar turn on the second
block commutes through each product. Leave it out, calculate the
complex amplitudes \(x,y\) in components 0 and 3, and multiply \(y\)
by \(-i\) at odd final homes. The probability of plus for an unknown
rate \(\theta_i\) is

\[
 p=\tfrac12|x+y e^{-ia\theta_i}|^2
  = A+\operatorname{Re}(B e^{-ia\theta_i}),\quad
 A=(|x|^2+|y|^2)/2,\qquad B=\bar x y .
\]

The contrasted opening reports cancel the common electric reading.
Neither the transactions, stop nor future contrasts depend on the sign
values. Either sign resets to the same preparation. Thus conditional
on that design, signs have independent Bernoulli likelihoods. This
uses the candidate's instrument law and the measured design. The
calculation draws no extra signs. The tests also propagate different
turns at every home and write in serial contact order.

## A calibration and a control

Maximize the log likelihood over 7,200 equally spaced angles on the
full circle. Fit the per-write model and separately fit a single turn
per triggered reading, replacing every age by one. The latter gives
0.75747 radians on level 1. On level 2 the first frozen forecast gains
313.76 nats over the second, with a positive gain on each settlement.
Even optimizing the second over the continuous circle on level 2
leaves at least 311.37 nats, by the cell bound below. Against zero the
first gains 592.33 nats. Against the declared \(\pi/6\) it gains only
0.055 nats. The data resolve accumulation through silent intervals
under these alternatives.

| Common phase per write | Signs | Best grid angle | 95% outer set in radians, rounded out |
|---|---:|---:|---|
| Level 1 | 984 | 0.52534 | 0.454 to 0.596 |
| Level 2 | 5,272 | 0.52622 | 0.508 to 0.545 |
| Level 2 omitting 6093 | 3,919 | 0.52273 | 0.503 to 0.543 |
| Level 2 with no crossing | 176 | 0.35692 | −0.016 to 0.705 |

The last two are overlapping sensitivity checks. The stationary subset
retains zero under this test. Only 13 of those signs have age above one.

## What separates the homes?

Assume a constant phase per address across four level 2 preparations.
A home with two independent rows \((\operatorname{Re} B,
\operatorname{Im} B)\) of age one determines both cosine and sine from
its **probability law**. At 318 of 320 origins the smaller singular
value of this matrix exceeds \(10^{-6}\). The other two also admit a
test. If distinct angles \(m+d,m-d\) gave identical probabilities,
then for every row

\[
 \operatorname{Im}(B e^{-iam})\sin(ad)=0.
\]

One nonzero age-one coefficient forces \(m=\arg B_1\pmod\pi\).
At that midpoint the rows with imaginary component above
\(10^{-6}\) in absolute value have ages 2, 3, 6 at origin 185 and
20, 23 at 272. Both lists have greatest common divisor one. Hence
\(d\) would be a multiple of \(\pi\), contradicting distinct angles.
These are numerical checks of a sufficient condition for identification
modulo a turn. The smallest retained absolute components at those two
homes are 0.0257 and 0.0337.

A single sign per row gives much less precision than knowledge of
its probability. Use the two delivery addresses and the two other
origins with largest age-one smaller singular value. Selection uses
the design alone. Allow four separate rates with simultaneous 95%
coverage. Home 0 has 19 signs and five retained intervals on
\([0,2\pi]\). Home 319 has 14 signs and retains 0.00567 to 6.26443
radians. Homes 244 and 255 have 28 and 29 signs and disconnected
sets. The [full intervals](clock_fit.json) show why a precise ratio
for individual homes would be unjustified.

Pooling even origins separately from odd ones gives a stronger
comparison under an extra assumption of one rate per group. The
best grid rates are 0.52971 and 0.52185. Their simultaneous 95%
sets give **0.9129 to 1.1311** for even divided by odd on the
positive branch below one full turn. Grouping uses origin parity.
Final home parity sets the analyser, and the two parities can differ.

## Coverage and resolution

Write \(L_\theta\) for the probability of the observed signs. On
level 1 use the uniform mixture of grid predictions as \(Q\).
On level 2 use the frozen level 1 prediction. In each case
\(E_\theta[Q/L_\theta]\le1\) under the stated conditional law.
Retaining \(L_\theta\ge\alpha Q\) gives coverage at least
\(1-\alpha\) by Markov's inequality. Use 0.05 per standalone
comparison, 0.025 per parity group and 0.0125 per selected site.
The last two families use separate union bounds. The result concerns
the specified model and analysis, without adjustment for other
retrospective searches.

For each grid centre let \(q_j\) be the probability of the sign
actually observed and \(q'_j\) its angular derivative. Throughout
the cell of half width \(r=\pi/7200\), tangent bounds on the logarithm
and \(|q_j''|\le |B_j|a_j^2\) give

\[
 \log L\le \sum_j\log q_j+
 r\left|\sum_j q'_j/q_j\right|+
 \tfrac12 r^2\sum_j |B_j|a_j^2/q_j .
\]

Keep the whole cell if this upper bound reaches the cutoff, with a
numerical allowance of \(10^{-8}\) nats. The statistical argument is
finite. The link computations and bounds use floating point.

## What a clock comparison would add

For variable increments replace \(a\theta_i\) by their sum between
resets. Moving phase between silent writes while preserving this sum,
or adding full turns, leaves all these probabilities unchanged.
No sign sees the tail after the last reset in the window. Writing a
phase as \(\omega_i\Delta\tau_i\) also permits independent changes
\((\omega_i,\Delta\tau_i)\mapsto
(\omega_i/c_i,c_i\Delta\tau_i)\) at every home for positive \(c_i\).
The other Loom channels do not read those factors separately.

A duration ratio therefore needs a common frequency standard and an
unwrapping convention, or a separate implication fixing them on these
same records. A useful comparison would keep two identified reference
clocks at matched locations and compare their accumulated phase
between independently identified signal returns. The
[spacetime paper](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
uses paired radial answers and independent tally bits in
**prop:written-clock**. The alternative **prop:pair-history-clock**
requires the modular flow of a limiting current and matched optical
labels. The hand-sign test establishes neither identification.

~~~sh
python -B -m model.candidate_laws.unison_loom.clock_fit
python -B -W error -m pytest -p no:cacheprovider -q model/candidate_laws/unison_loom/test_clock_fit.py
~~~
