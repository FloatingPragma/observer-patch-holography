# Can the signs distinguish the two-frequency hand?

**Yes on every tested history.** The supplied Spindle turn
predicts these Shuttle signs better than the Loom turn or the
other four distinct controls. Adding a whole fast revolution
between writes leaves every forecast unchanged.

[Plan](PLAN.md) · [Reader](read.py) · [Scores by history](scores.json)
· [Independent check](test_hands.py) · [Deliveries](../quiet/sample/receipts.json)

## 2a · Conditional prediction

Homes 0 and 319 recover the same active records on twelve
unmodified quiet L2 starts. Use every sign in the fixed
22-write prefix to limit numerical drift. Count matching
copies once. Of 17,229 signs, 16,775 follow at least one
hand exchange in that write.

Use the posted contact order on each write and reconstruct
the link from opening differences and signed transfers.
The comparison words determine the sign locations. Predict
every sign before reading outcomes. The two port rotations,
exchange trigger and reset stay fixed. The identity-link
control exchanges the hands without rotating them across
the link. A [second implementation](test_hands.py) checks
one full prefix using the law's matrices and earlier legal
layers.

| Alternative | Smallest nominal log likelihood advantage across twelve starts |
|---|---:|
| Loom free turn | 117.21 |
| No free turn | 184.75 |
| Identity exchange link | 187.68 |
| Half the nominal duration | 114.44 |
| Half duration with one extra fast revolution per full write | 482.46 |

Values round down in natural units. The [hand](../../unison_spindle/law.py)
uses fresh draws and resets after each reading. Sign outcomes
affect neither the next comparison nor the stop. Conditional
on the recorded settings, the likelihood ratio of nominal to
alternative has expectation at most one when the alternative
is true. Thus 60 comparisons at a log ratio
above $\log(6000)$ have family error at most 1% by a union
bound. The nominal log loss on every history lies within 1.60
predicted standard deviations of its mean. The moved subset
is a diagnostic on the same signs.

## 2b · What time does this identify?

One reference write has modular interval $\pi/(6\log 3)$.
At integer writes a shift by $2\pi$ in the fast angle
multiplies that block by one. The largest probability
difference was below $1.73\times10^{-15}$. The half-duration
controls show how the branches can differ at a fractional
step. The actual observations contain no such intervening
reading. Neither unique unwrapped frequency nor proper time
on a moving trajectory follows.

## Replay from the repository root

~~~sh
python -m model.candidate_laws.unison_shuttle.hands.read
python -m pytest -q model/candidate_laws/unison_shuttle/hands
~~~
