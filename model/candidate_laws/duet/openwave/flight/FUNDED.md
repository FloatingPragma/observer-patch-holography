# A fixed comparison at 2–3 with minimum funding

**Observer 2 records tag 4 with certainty. Observer 3 can record
4, 0 or 3.** With the same strict setting and the same input at 13,
three preparations distinguish all three coordinates of the upper
hand released at 0. A fourth checks the prediction. These are
conditional detector probabilities from [Duet](../../SPEC.md).

[Native replay](funded.py) · [Probabilities](funded.json) ·
[Keep every answer with controlled offers](RETRY.md) ·
[Earlier polarization test](POLARIZATION.md) · [Payment criterion](TRIGGER.md)

## 1 · Fund the two approaches

Start with a double at 0, a vacancy at 13, other loads single and
blank edges. Place six reserve halves at each home, then add two at
0, three at 13 and one each at 1, 2, 18, 8 and 3. Use these movements
in order.

* Move the double 0→1→2. The two panel digits refer in order to
  0–1 and 1–2. A one inserts one approved hold of the double on
  that contact immediately before the move. A zero adds nothing.
* Move the vacancy 13→18→8→3. On **all five moves** keep work 3
  and tag 4 at the newly single home. These read the hands that
  the two signs pass on their way in.
* Keep both ready at 2–3 on setting zero. Retain every terminal
  work and tag answer. Each of the two observers counts a tick
  here. It is the second tick at 3 and the second at 2 plus
  any hold on 1–2.

The five blank crossings each cost one half from each participant.
All reserves then lie at the floor. The field costs five whole units
while the pair still costs two. This proves that the ten extra
halves are necessary **for this entrance**. At cancellation each
crossing hand gains one half. Only 2 and 3 have seven halves, and
only faces 0 and 7 can pay.

For two matched variants add one further half. To end with it at 4
add it at 4 from the start. To end with it at 8 add it at **3**
because the move 8→3 takes the price at 3 back to 8. Every home
apart from 3 ends with upper hand $e_4$ up to phase.

## 2a · Predict the meeting tags

Let $T_j$ be the native turn through $+\pi/6$ on port $j$.
Use an upper input $x=a e_3+b e_4$ at 0, the following single
input at 13 and $e_4$ everywhere else.

$$
y=(T_5 T_0 T_1 T_0)^\dagger e_4 .
$$

The vacancy undergoes the four turns inside the parentheses, right
to left. Its output at 2 is $e_4$. The ready filters are scalar on
the upper doublet, all crossing edges are blank and the strict sign
is common to both upper inputs. As a control, changing only the
strict setting to one gives tag 4 probability .930902 at 2 on panel
00 with $x=e_4$ and terminal work 3 at both homes.

Each hold contributes the inverse of the next moving turn. For
panel digits $i,j$ the hand received at 3 before detection is,
up to phase,

$$
z=T_5^\dagger (T_0^\dagger)^{1-j}(T_1^\dagger)^{1-i}x .
$$

Thus $q=|z_4|^2$ gives the probability of tag 4. Tags 0 and 3 each
have probability $(1-q)/2$. The checker sums the nine pairs of
work answers on the native instrument and tests these predictions
on eight inputs, four panels and three budgets.

With $x=(e_3+(3+4i)e_4/5)/\sqrt2$ the four values are .533394,
.665415, .412828 and .287490. In the coordinates
$(|a|^2-|b|^2,2\mathrm{Re}(\bar a b),2\mathrm{Im}(\bar a b))$,
$q$ is affine with offset $1/2$. The first three rows of the
[response matrix](funded.json) have smallest singular value .17453.
Panel 10 is held out. Using only 00 gives one projection of an
unknown input. Reordering the two disjoint approaches alone cannot
supply more axes.

## Probability of the complete preparation

The weights include the exact uninterrupted proposal sequence,
all required ready answers, the five selected work and tag pairs
and both ready answers at cancellation. Each specified load offer
has weight $13/1200$. These totals are independent of the input
polarization at fixed panel and funding.

| Panel | Holds | Minimum or extra at 4 | Extra ending at 8 |
|---|---:|---:|---:|
| 00 | 0 | 1.24652e−13 | 1.20817e−13 |
| 01 | 1 | 1.27105e−15 | 1.23194e−15 |
| 11 | 2 | 1.28111e−17 | 1.24169e−17 |
| 10 | 1 | 1.25639e−15 | 1.21774e−15 |

The extra half at 3 affects one ready answer at 8→3, multiplying
the weight by $e^{-1/32}$. The preparation uses supplied input
rays and selected records. The receiver comparison here ends at
cancellation. It makes no claim about selection of the paying face
or propagation of polarization beyond that event.

Run `python -B -m model.candidate_laws.duet.openwave.flight.funded`
from the repository root.
