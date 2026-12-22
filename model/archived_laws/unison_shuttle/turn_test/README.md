# Does a transported clock detect more than a central phase?

**Yes, given the recorded paths and calibrated turns.** Changing
only the relative phase between two blocks of the hand cannot
account for the pooled signs. Even allowing a different phase on
every crossing, the comparison clears the planned threshold across
sixteen preparations. No individual history clears that strongest
test on its own.

[Plan](PLAN.md) · [Forecast](predict.py) · [Reader](read.py)
· [All scores](signs.json) · [Independent checks](test_signs.py)

## 1 · Same settlements, withheld readings

Use both [neutral branches](../twins/README.md) of every L1 start.
Homes 0 and 79 verify the [same records](../twins/sample/receipts.json).
Count a copied sign once. The [manifest](../twins/sample/manifest.json)
has SHA-256
`997c9651a9c9662f3ee743e649382082b585eb15cc8e807ad4709bafad08b0b3`.
The archive has already served for energy comparisons.

Each home counts [reference intervals](../hands/README.md)
of $\pi/(6\log 3)$ per active write. Keep labels 2 to 22 or
earlier consent. Label one is common to both arms and sets
the opening. Three histories end early at labels 14, 14 and 20.
Use the actual slot order, contact words, differences of the
two opening meters, geometry and supplied turn calibration.
Withhold the hand signs. The forecast never uses loop readings,
closing meters or future signs. It conditions on each path,
including the transfers that decide when a reading occurs.

## 2a · Which sign probabilities can a central phase produce?

Keep the [free turn](../../unison_spindle/law.py), port pulses,
exchanges, [measurement and reset](../../unison_weave/law.py#L69)
fixed. Set the initial link to the opening turn and initial
electric reading to zero. In the [full forecast](../../unison_loom/connection.py)
the lower home's gain $f$ enters the update

$$
E' = E + fY - G(U)/3,\qquad U' = U\exp(E'/3).
$$

Here $G$ is the loop gradient and
$Y=i\,\mathrm{diag}(1/3,1/3,1/3,-1/2,-1/2)$.
**Matched** keeps the full forecast's central electric coefficient
$\mathrm{Im}\,\mathrm{tr}(E'_{3})$ on every edge, using only
that multiple of $Y$ for transport drift. **Constrained** evaluates
the gradient on its own links and keeps only the central component
after each kick. Both retain all opening turns.

**Arbitrary** allows any later relative phase between the blocks.
All turns preserve the two blocks. Exchange passes the entire
hand to another home. Both outcomes reset the hand identically.
Consequently scalar phases on the two blocks can never change
the absolute values $a,b$ of their first components compared
with transport on the fixed opening links. The native positive
sign probability is $|x_0+\xi x_3|^2/2$ with $\xi=1$ at even
homes and $-i$ at odd homes. It must lie in

$$
I=[(a-b)^2/2,(a+b)^2/2].
$$

For example, on branch A of L1-840003, home 79 exchanges with
78 at label 12 and records a positive sign. The full forecast
gives 0.819. The interval is 0.092 to 0.317. This illustration
uses the largest forecast separation in that history. A single
positive sign is possible in all the models.

| Phase control | Distinct predictions | Combined log advantage | Expected under full forecast | Histories clearing threshold |
|---|---:|---:|---:|---:|
| Matched | 8,179 | 333.10 | 336.48 | 27/32 |
| Constrained | 8,179 | 441.78 | 424.88 | 31/32 |
| Arbitrary | 1,683 | 46.19 | 40.47 | 0/32 |

Of 8,377 scored signs, 8,179 follow an exchange in that write.
Distinct means a difference above $10^{-10}$, measured to the
nearest allowed probability for the interval test. The largest
absolute deviation of full log loss from its predicted mean
is 2.40 standard deviations rounded up, across all 32 histories.

### Why the interval test works

For full probability $p$, take $q$ to be the control probability
or $p$ clipped to $I$. Multiply the observed Bernoulli probability
ratios, full over control, to get $R$. Under any conditional
probability $s$ in the interval the expected factor is

$$
s p/q+(1-s)(1-p)/(1-q)\leq 1.
$$

This affine function is largest at the clipped endpoint when
$p$ lies outside, and constant otherwise. The allowed interval
can vary by sign. No common phase sequence has to realize all
the endpoints. A fixed control gives equality at $s=q$.
This argument conditions on the path and assumes the calibrated
instrument. Sign outcomes influence neither the path nor consent.

The two branches share the hand random stream. For each pair
use $\sqrt{R_A R_B}$, whose expectation is at most one by
Cauchy–Schwarz even under arbitrary coupling. Multiply those
scores over independent starts. Markov's inequality and a union
bound give a conditional family error of at most 1% for three
controls on 32 histories and one combined comparison each, using
the log threshold $\log(9900)=9.2003$. Combined evidence describes
repeated preparations. No receiver has all those histories.

## 2b · Limits of the comparison

* Label one and every sign untouched by exchange in its write
  have identical predictions. Multiplying every later transport
  link by a scalar fifth root of unity is also invisible. Each
  hand acquires only an overall phase, conjugated on reversal.
  The largest numerical change was below $9\times10^{-16}$.
* A separate loop derivative, exponential, free turn and legal
  order, also tried with opening contrasts shifted one spacing,
  changed prefix probabilities by less than $2.7\times10^{-13}$
  and log comparisons by less than $1.7\times10^{-12}$.
  In six histories a probability later changed by over $10^{-5}$,
  first at label 100 and eventually by as much as 0.862.
  No later signs enter the scores.
* This identifies a response beyond scalar block phases with
  the stated apparatus. Other within-block rotations or an
  emulator of the same conditional probabilities remain possible.
  The comparison leaves open the [terminal energy split](../twins/FIELD.md),
  unique gauge dynamics, independent clock calibration and gravity.

## Replay from the repository root

~~~sh
python -m model.candidate_laws.unison_shuttle.turn_test.read
python -m pytest -q model/candidate_laws/unison_shuttle/turn_test
~~~
