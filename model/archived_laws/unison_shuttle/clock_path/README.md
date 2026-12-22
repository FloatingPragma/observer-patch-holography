# Can a fresh clock reading retain evidence of the earlier path?

**Sometimes.** A reset erases the earlier preparation of the
hand. A later exchange can carry it across a link that still
responds to the earlier path. On L2-243191 the two allowed
routes have equal length and the same winners at the boundary.
Both the field readings and later signs of reset hands favour
the route in the delivered transactions.

[Plan](PLAN.md) · [Reader](read.py) · [All results](signs.json)
· [Checks](test_signs.py) · [Clock comparison](../hands/README.md)

## 1 · Two accounts of one quiet history

At write 8, corner 24, homes 0 and 319 can compare the two
[allowed currents](../quiet/AMBIGUOUS.md) between a double at
285 and a vacancy at 125. One takes 285 → 282 → 117 → 125.
The other takes 285 → 277 → 122 → 125. The second is recorded.
Both agree with the order, final loads and boundary signs.
They differ by one unit of circulation. The next twenty
writes of opening averages and loop readings favour the
second by 10.89 detector errors from the midpoint.

## 2a · Forecast fresh signs while withholding the meters

Hide the ring transfers on the cancellation write. Use the
first opening differences and the other transfers to predict
the two possible link responses. Use the recorded contacts,
their ordering and the opening **differences** after cancellation.
No opening average, closing level, loop report, launch turn
or preceding hand sign enters the forecast.

Mark all hands unknown after cancellation. Each local active
write gives one reference modular interval $\pi/(6\log3)$.
Apply the free turn, port turns and transfers in the actual
contact order. A mark travels with its hand. At a recorded
read the next preparation is the same for either outcome.
Score only a transported hand with a documented reset after
cancellation and before the scored write. An unmoved hand
has identical predictions under both routes. The [independent
clock reader](../hands/read.py) checks the realized branch
on the common prefix of this example.

On these 750 signs the natural log likelihood advantage
of the recorded path is 9.70, compared with expected 6.07.
Restricting to the 741 signs read outside the six source
homes gives 5.15. This restriction concerns where the sign
was read. It allows travel through a source home.

## 2b · How often is this decisive?

Repeat on every [quiet cancellation with two legal routes](../quiet/ambiguous.json).
One of 43 has no subsequent reading. Score the Bernoulli signs
under the two predictions on the same later transfers. The
expectation is the sum of conditional binary relative entropies.

| Selection | Readable windows | Favour recorded | Favour alternative | Recorded over 100 to 1 | Alternative over 100 to 1 |
|---|---:|---:|---:|---:|---:|
| All eligible hands | 42 | 37 | 5 | 16 | 0 |
| Read outside source homes | 42 | 36 | 6 | 12 | 0 |

At least one window clears the threshold on nine of the twelve
histories. The most adverse comparison
favours the other path by a factor of about 38. Moving the
initial contrasts one floating spacing changes the log
comparisons by less than $10^{-7}$. Windows can overlap and
the example was chosen after scoring. The threshold is
exploratory. These are conditional instrument likelihoods.
They exclude the probability of the supplied path, comparisons
and later transfers. The same charged interface responds to
the links, so this clock cannot stand in for an independently
calibrated neutral probe of gravity.
