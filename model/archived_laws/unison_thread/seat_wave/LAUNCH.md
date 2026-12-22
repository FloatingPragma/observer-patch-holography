# Can one field forecast both a meter and a departure?

**On one larger sphere, yes for the tested alternatives.** On
L3-1963001 the same measured transfers and opening contrasts
predict both the next loop readings and which way an isolated
load first moves. The joint forecast beats the additive one
on each comparison. **Vacancies carry the movement result.**
The comparison on doubles alone goes slightly the other way.
The three smaller spheres resolve the field comparison but
leave the movement comparison against addition open.

[Small sphere plan](LAUNCH_PLAN.md) · [Results](launch.json)
· [Larger test fixed after L2](LARGER_PLAN.md) · [Result](larger.json)
· [Second calculation](launch_check.json) · [Replay](REPLAY.md)

The [separate repeat and retention test](STAY.md) adds a
second L3 sphere and follows the load through the receiving
home's close.

## 1 · Which histories did the observer get?

Every run used [Thread](../law.py) with ordinary random
initialization and fresh offers through consent. No launch was
scripted. Receivers 0 and the last home agree on all active
comparisons in each run. They seal their deliveries on separate
local labels. An active interval on each origin's modular
reference is $\pi/(6\ln 3)$. No clock times are assigned within
a write.

| Start | Active writes | Seal at 0 | Last home and seal | Closes scored | First omitted difference |
|---|---:|---:|---|---:|---:|
| [L2-1962001](launch_receipts.json) | 136 | 160 | 319 on 158 | 63 | 1.29 × 10⁻⁷ |
| L2-1962002 | 91 | 115 | 319 on 113 | 77 | 1.27 × 10⁻⁷ |
| L2-1962003 | 87 | 111 | 319 on 109 | 70 | 1.49 × 10⁻⁷ |
| [L3-1963001](larger_receipt.json) | 125 | 173 | 1279 on 169 | 65 | 1.67 × 10⁻⁷ |

Each history stands alone. Receiver 0 reads the agreed reports
at seal. **None of the eligible launches was at home 0.** This
is a prediction with later readings withheld from an observer's
delivered history. Live access to all earlier reports at their
original labels is unproved.

The [two readers](launch.py) take the first offer differences
and the ordered transfer words through t. One reads the lower
endpoint and expands the drift in a series. The other reads
the higher endpoint and uses the native block exponential.
Both start at the supplied electric zero with the supplied
port geometry. No stored link, private clock hand, later
transfer, closing meter, seed or loop outcome enters either
field forecast. Both the full and additive predictions must
agree across implementations to $10^{-7}$ in each electric
and loop component. All four runs hit this numerical stop
before the 96-close limit. On L3 the last accepted forecast
uses close 65 to predict label 66. None of the 125 active
writes was omitted from settlement or verification.

## 2a · What must the same interaction predict?

Use the [joint reader](MIX.md) on meetings, doubles and
vacancies together. For the additive alternative use the sum
of the two separate predictions, each including meetings,
minus one prediction from meetings alone. Apply this comparison
to both loop components and electric means. Keep the measured
inputs fixed in the two forecasts. Only the full original
histories are observations.

For the loop test, the next write measures four real trace
components per ring. The difference of the two squared
prediction errors divided by six gives the log likelihood
ratio favouring the full forecast. The calibration assumes
independent Gaussian errors of variance three.

For motion, take all [certifiably isolated origins](../first_move/README.md)
after the transfers on t. The closing meters and the next
order remain hidden. A double has sign q = +1 and a vacancy
q = −1. Let $m_i$ be q times the outward electric prediction
toward peer i. The prior loads and ballot guarantee single
partners until the first change. Independent closing errors
give a random decreasing order of the three signed meters.
Fresh offers give transfer probabilities 1/2, 1/4 and 1/8
in that order, and a miss with probability 1/8.

The reader integrates over the ranks before scoring the actual
first change. An [independent integral](launch_check.py)
conditions on the selected edge's standard normal error z.
Each other edge can prevent departure there only if it comes
earlier and actually moves the load. With standard normal
density $\phi$ and distribution $\Phi$ this gives

$$
 p_i=\frac12\int \phi(z)\prod_{j\ne i}
 \left(1-\frac12\Phi((m_j-m_i)/\sqrt3-z)\right)\,dz .
$$

The two probability calculations agree within $10^{-12}$.
The [checks](test_launch.py) recover the same isolation set
by tracing possible arrivals backwards. After scoring, the
withheld closing ranks and next offer signs reproduce the
outcomes read from both endpoints.

Compare with additive steering, averaging the probabilities
for opposite q at fixed field, and giving each direction 7/24.
All alternatives keep the same miss probability. Use natural
log units. A positive score above $\log(3000)=8.0064$ favours
the joint forecast. The negative threshold favours the rival.

| Start | Loops, log ratio | Loop components | First trials | Misses | Motion vs additive | Motion vs sign average | Motion vs uniform |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1962001 | 7,054.52 | 40,824 | 171 | 19 | 7.49 | 3.54 | 3.40 |
| 1962002 | 8,900.98 | 49,896 | 218 | 29 | 1.46 | 8.21 | 8.41 |
| 1962003 | 8,669.65 | 45,360 | 186 | 18 | 4.14 | 2.63 | 2.57 |
| 1963001 | 29,898.64 | 166,920 | 631 | 72 | 16.54 | 12.45 | 13.28 |

Only measured outcomes enter these scores. The accumulated
expected log ratios against additive motion at the observed
opportunities are 3.74, 3.86, 3.74 and 13.47. The first three
motivated the separately planned larger test. The **descriptive**
split of its 16.54 consists of +18.94 for 467 vacancies and
−2.41 for 164 doubles. No separate threshold was reserved for
either sign. Absolute loop checks added afterwards give two-sided
chi-square probabilities 0.254, 0.477, 0.877 and 0.771 under
the supplied precision. The loop noise does not drive any of
these selections.

### Why a stopped history can be scored

Before the fresh closing noise the current loads determine
whether there is another write. The numerical comparison uses
only earlier inputs and current transfers. Eligible origins
at one close have disjoint incident seams. Conditional on this
past, their fresh steering errors and deciding offer signs
are independent. The first destinations can all be read
before the next closing errors. For each specified rival the
product of full over rival conditional probabilities has mean
one under that rival, also at this bounded stopping rule.
The same argument applies separately to the loop comparison.
No inference conditions on the future predictor sequence.
The two scores are never multiplied together.

One direction of one test has false rejection probability
at most 1/3000 under these assumptions. The L2 plan allows
ten directions per start, giving at most 0.01 in total.
The separate L3 test keeps the threshold. The statements
assume ideal independent draws and calibrated decoding. The
arithmetic agreement check is a numerical safeguard.

## 2b · Does a common attraction remain?

For each neighbour sum the [measured loop cost](POTENTIAL.md)
over its three corners at t. This comparison alone uses those
earlier noisy readings. For the highest and lowest costs
multiply the predicted odds of moving to the higher one by
a common factor. Compare the two destinations conditionally
whenever one of them was reached. Invert the likelihood ratio
against factor one.

| Start | To higher | To lower | Predicted higher among the two | Compatible added log odds |
|---|---:|---:|---:|---|
| 1962001 | 57 | 48 | 53.28 | [−0.663, 0.972] |
| 1962002 | 57 | 57 | 56.70 | [−0.758, 0.779] |
| 1962003 | 56 | 61 | 59.13 | [−0.883, 0.654] |
| 1963001 | 182 | 192 | 188.64 | [−0.503, 0.355] |

All intervals include zero. Even on L3, factors from about 0.60
to 1.43 remain compatible. This test concerns the noisy reading
at a prospective neighbour. An effective gravitational source
would need an independent relation to energy and range.
Attraction already mediated through the electric forecast
would also escape a test for an additional term.

A load may move again in the same write. A first transfer
does not establish persistence, net displacement or a free
body. To use the [clock and motion argument](../blind_release/README.md#2b--what-is-still-missing)
the same source must predict independent clock differences
and motion over calibrated intervals. An expanding volume,
a stable particle and the gravity implication remain open.
