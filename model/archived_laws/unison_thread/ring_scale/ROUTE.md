# Which path left these readings?

**2a.** In one prepared L3 comparison, observer 397 can recover the
path from its own noisy loop readings, given two calibrated predictions.
In a new ordinary L2 comparison the nearest outside observer cannot
do so at the specified threshold. All arms reached consent. The
three pairs below represent **two** random initializations.

[Plans for L3](ROUTE_PLAN.md), [L2](TRANSFER_PLAN.md) and
[the L2 follow-up](NEXT_PLAN.md) · [L3 scores](blind.json)
· [L2 scores](transfer.json) · [Replay](REPLAY.md)

## 1 · What changed in the delivered journals?

On L3-1643001 the [meter preparation](../one_write/FORK.md)
gives two paths returning a vacancy to 397. Both have the same
rare change to the 394–441 closing error on 54. Reverse the
394–441 pair on 55 to obtain the short path. These are controlled
histories. The [ordinary return](../one_write/LARGE.md) has no
such change. Use only the meter and short arms for the L3 scores.

The two versions at 397 agree on 55. The next comparison with 394
can tell them apart by the order of encounters. The routes give
the same final loads on 55. Their current difference is the
[oriented boundary of one ring](../route_audit/README.md).
All gains on 56–78 agree. The appointment lists and words can
already differ within this window.

Write $D$ for the home by edge incidence matrix and $B$ for the
edge by corner matrix in the [step test](README.md). Every ring
is closed, so $DB=0$. Both the initial difference $B_{335}$ and
every subsequent force difference are in the kernel of $D$.
Induct on the electrical update through 78. For every list of
home weights $w$, the **predicted** opening average difference
has zero projection on $D^\top w$ through 79. With independent
noise the two distributions of each such projection are identical.
Numerical divergence residuals are below $3.2\times10^{-14}$ in
both readers. A charge map made only from these projections
necessarily loses this distinction. The two trace meters can
retain it.

## 2a · One masked delivery at a time

Give the reader the two candidate transfer lists, both drawn from
actual settlements. Give it the chart, initial pulse and the common
gains before and after the choice. The L2 write-1 case below requires
two different pulses. Compute two predictions before scoring a
packet. Remove the identifying words, later partner order, closing
meters, hands, receipt times and offer differences from the outcomes.
Use only the four real loop components and the average of each pair
of opening offers. Each has independent error of variance three
conditional on the supplied inputs. For predictions $a,b$ score
**one** packet $x$ by

$$
 L={(a-b)\cdot(x-(a+b)/2)\over3},\qquad
 Z=\|a-b\|/\sqrt3 .
$$

An advantage exceeding $\log100=4.60517\ldots$ in magnitude
selects a route. A positive $L$ favours the first. Under equal
priors and these two known means the ideal probability of a correct
forced choice is $\Phi(Z/2)$. This is a property of the conditional
instrument. It is not an observed accuracy from independent repeats.
The local outcome mask does **not** make the required predictions
local. The transfers used to calculate the predictions include
reports from other homes and arrive by seal. This is a test of
what an observer can infer from a completed record after hiding
the direct answer.

| L3 measurements on 56–79 | $Z$ | Long receipt, $L$ | Short receipt, $L$ |
|---|---:|---:|---:|
| Loops at 397 | 5.606 | +18.70 | −12.73 |
| Opening means at 397 | 1.107 | +1.03 | −0.20 |
| Both at 397 | 5.714 | +19.73 | −12.92 |
| All sites, both | 22.998 | +267.82 | −261.08 |
| Outside the six changed homes and 397, both | 20.702 | +205.76 | −222.82 |

Every mask includes each edge or corner just once. Outside excludes
every incident instrument. The local comparison uses 360 real
readings. The two reported scores in each row are dependent. The
simulations use the same draws, giving the check
$L_{\rm long}-L_{\rm short}=Z^2$ up to arithmetic error.
There is no subtraction of the two packets in the scoring rule.
The earlier [paired comparison](../route_audit/README.md) examined
contrasts, so treat the L3 result as retrospective.

## 2b · Does it carry over to an ordinary opening?

The [fresh 320-home sphere](../ordinary_fork/README.md) uses
seed 1652001. Observer 0 selects using appointments, words and
the chart. A complete rerun reverses only the needed offers.
The ordinary, first intervention and second intervention settle
in 125, 171 and 79 active writes. The full deliveries at the
selected detectors agree with the endpoint copies in each run.

The first selection changes a vacancy path from 78–66–67–65
to 78–79–76–65. The reversal is on **the initial write**. It
changes a pulse used to initialize the connection. This is a
failed common-preparation test. Supply both candidate pulses
and keep these scores as a two-preparation comparison only.

Restricting the same selection to later writes gives the follow-up
at 2, corner 3. The vacancy goes from 224 directly to 160 or
through 208, 192 and 176. This time the histories share the
first pulse and the gain difference is a pure circulation.
Detector 163's **own second word at 2 reveals the path**. It
reads 30 or 40. Cover that entire contact record in the field
test. The subsequent gains agree at 3 and 4, then differ on 5.
The last loop and opening means on 5 still precede this change.
Use all eligible readings through that label in both tests.

| Choice and mask, both meters | $Z$ | Ordinary, $L$ | Changed, $L$ |
|---|---:|---:|---:|
| Write 1, local at 1 | 0.695 | +0.44 | −0.04 |
| Write 1, all | 5.865 | +0.91 | −33.48 |
| Write 1, outside | 2.463 | −0.49 | −6.56 |
| Write 2, local at 163 | 0.512 | −0.28 | −0.54 |
| Write 2, all | 2.752 | +1.31 | −6.27 |
| Write 2, outside | 0.436 | +0.11 | −0.08 |

Both readers agree. At the specified threshold **neither local
comparison decides the route**. The full packet clears the
threshold only on the changed arms. In the clean follow-up even
a forced choice on the 45 local coordinates would be correct
about 60% of the time under the model. A changed appointment can
be a much sharper detector than a short series of field readings.
The fresh comparison changes several factors at once, including
the sphere size, path and observation window. It cannot identify
which caused the weaker separation.

[Inputs for 397](masked/sealed.json) · [Reader](blind.py)
· [Fresh inputs](fresh/receipts.json) · [Transfer reader](transfer.py)

These comparisons show a way in which a circulating component of
the current can be distinguished from a change of charge density.
The [hand measurements](../route_hand/README.md) check a different
consequence on ordinary records. Neither establishes a particle mass,
the number of spatial dimensions, or [physical gravity](GRAVITY.md).
