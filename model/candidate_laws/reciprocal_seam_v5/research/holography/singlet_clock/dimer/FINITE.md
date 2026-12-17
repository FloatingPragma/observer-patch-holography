# Can the clocks date a moving pair?

**2a · The two neutral panels date all 17 stops.** On
the longer line at ordinary contrast, about four out of
five launches put the negative charge and the empty home
together in a distant region. They start entirely outside
that region. Letting the two marks walk independently gives
less than one in five, even after discarding coincidences.
The simple clock suggested by the two frequencies of the
repeated line fails on both finite guides.

[Plan](FINITE_PLAN.md) · [Guides and definitions](README.md)
· [Inputs](prepare.py) · [Collider calculation](observe.py)
· [Counts](counts.json) · [Clock reader](dates.py)
· [Outcome reader](reader.py) · [Stop key](key.json)
· [Checks](test_measure.py)

These are simulated continuations with supplied inputs,
no intermediate questions on a free flight and fresh copies
at each stop. The archive supplies the contacts and priorities.
The test uses the same home names, direction and manifest as
the [guide comparison](README.md#what-is-supplied).
Positions below count seats along the path. On Level 202
that order need not be shortest distance in the full network.

## Two neutral clocks

Home reports locate the vacancy released at the first
home among neutral singles. Disjoint contacts (0,1),
(2,3) and so on report which pair holds the neutral
single released at the last home among vacancies. Each
contact reports once per list. The detectors on the flight
have no access to the neutral readings during propagation.

For each clock compare its histogram with the predicted
histogram at every whole return from 0 to 360. Use the
[velocity experiment](../../common/settled/velocity/velocity.py)
to exponentiate the matchings for calibration. Exchanging
vacancy and neutral names preserves all swaps and gives zero
electric price in each case. The simulated observations
instead compose the [Collider columns](columns.json).
Keep a date if every entry agrees within .000675, using
the unrounded allowance below.

At both levels the contact panel has one tie. The single
can move only within the last contact in the first list,
so 0 and 1 are identical to this panel. Ask also whether
the last home holds the single on fresh copies. Its
probability is one at zero and one half at one. With
this question each pair of possible dates differs in some
entry by more than .02, separately for either clock and
guide. The two panels decode the following sets from
shuffled counts, before checking the key.

| Level | Decoded lists from release |
|---|---|
| 202 | 0, 5, 9, 11, 28, 56, 84, 113, 167, 334 |
| 4 | 0, 30, 48, 60, 69, 137, 274 |

A control drawing a uniform mixture over all 361 dates
matches none. One pair of clock banks per stop serves
every question at that stop. This requires the comparison
of starts and stops across replicas, whole returns, known
exchange and the sealed order. The clocks share those
inputs. The result gives elapsed local record counts,
including waits, by multiplying by four or five. It does
not establish proper durations or clock rates under a
change in the gravitational source.

## Where the two readings go

Use the positive current from the [exact crossing](PROOF.md#the-exact-crossing)
as a preparation recipe. Multiply it by
$(-1)^j e^{i\alpha j}\cos(\pi(2j-c)/(2w))$ for
$|2j-c|<w$, retaining $1\le |r|\le7$. Here $x=2j+p$
is the negative seat and $x+r$ the vacancy. Use $(c,w)=(3,4)$
or $(23,15)$, with $\alpha=0,.4$. Apply the inverse
order change at zero price, restrict both readings to
seats 0 through 7 or 0 through 39 and normalize. This
fixes the input coefficients for all fields. The prices
during release follow the actual fields, with the
zero-price control reported separately.

Each home reports charge and load. A far success needs
both marks at seats 8 onward or 48 onward and their
separation between one and three. The second stop is
44 local counts on Level 202 or 300 on Level 4.
Each table entry gives the observed fraction of all
launches at that stop, with simultaneous error below .0007
including display rounding.

| Level | $C$ | $\alpha=0$ | $\alpha=.4$ |
|---|---:|---:|---:|
| 202 | 1 | .66374 | .72675 |
| 202 | −1 | .65425 | .71851 |
| 202 | 3 | .64045 | .69909 |
| 202 | price removed | .66320 | .72742 |
| 4 | 1 | .77832 | .81519 |
| 4 | −1 | .77749 | .81758 |
| 4 | 3 | .48993 | .55710 |
| 4 | price removed | .84831 | .86105 |

On separate copies each disjoint contact in the far region
asks for total charge −3 in thirds and total load one.
This detects both marks on that contact without resolving
their order. The home reports predict these frequencies by
adding the two orientations. All 32 free comparisons, both
stops included, agree within the sum of errors.

Compare with the same joint launch evolving by independent
exchanges even at a shared contact. Keep coincidences as
failures. Also divide the upper rate by a lower bound
on the probability of distinct sites. At every second
stop the lower free rate exceeds even that upper ratio by
over .19. Copying both placements at every matching gives
a smaller rate than the free one at every tested stop.
At the first stop on Level 202, after five lists, the
independent reference actually arrives together more
often than the free pair. On Level 4 at 30 lists the
free pair leads. The endpoint comparison tests specific
alternatives. It cannot certify an uninterrupted trajectory,
an exclusive binding mechanism or stability away from
the guide.

## Can one read the predicted beat?

For this separate preparation use each pair of trial lines
in the [frequency table](PROOF.md#lines-at-the-supplied-fields).
Make the component at $p=0,r=1$ real positive. Multiply
by $(-1)^j\sin(\pi(j+1)/(n/2+1))$, retaining both marks
on the $n$ seats. Normalize the lower line, subtract its
projection from the upper and normalize that. Transform
both by the inverse order change **at the test field**.
This gives two supplied inputs $a,b$.

On independent copies release $(a+\xi b)/\sqrt2$ for
$\xi=1,-1,i,-i$. Ask a bare charge question (negative
at any even seat) or the joint question (also a vacancy
immediately to its right). In terms of the four observed
fractions the complex interference is

$$
Z_t=(p_1-p_{-1}+i(p_{-i}-p_i))/2.
$$

Two pure return lines with the predicted split $\Delta$
give $Z_t=e^{-it\Delta}Z_0$ for either fixed detector.
Use the four nonzero stops in the plan. On Level 4 the
joint magnitude falls from .10505 to .02024 at 48 lists.
On Level 202 at $C=1$ it falls from .10269 to .01379 at
nine lists. Each magnitude has error below .00096.

All 32 complex comparisons exclude the predicted rotation.
Thirty exclude even a constant magnitude. The two ties
on magnitude alone are even charge at $C=1$ after 84 lists
and $C=3$ after 56 lists, both on Level 202. Thus the
given finite preparations fail as a common two-line clock.
Finite momentum width, the ends and additional lines
remain possible explanations. The conclusion leaves the
unlimited relative-coordinate theorem intact.

## Resolution and replay

Use $N=2^{24}$ independent simulated copies per binary
question or histogram. Use fewer than 20,000 binomial
marginals including controls. Hoeffding and the union
bound give simultaneous sampling coverage at least 99%
with allowance

$$
e=\sqrt{\log(2\cdot20000/.01)/(2N)}+10^{-6}.
$$

The final term allows for numerical rounding. The simulator
rounds probabilities to billionths and normalizes histograms.
The [checks](test_measure.py) independently exponentiate
the full 96-home matching generators on both flight inputs
and a delocalized probe. Differences in joint vector norm
are below $2\,10^{-12}$ per tested matching. These numerical
comparisons check the implementation. The coverage is for
the simulated draws with the declared apparatus. For a beat
use $\sqrt2 e$ per complex reading. Add $2t\,10^{-9}$
for the bounded angle errors when comparing with the
predicted rotation.

With [the module prefix](README.md#reproduce) run

```sh
python -m "$m.observe"
python -m "$m.reader"
```
