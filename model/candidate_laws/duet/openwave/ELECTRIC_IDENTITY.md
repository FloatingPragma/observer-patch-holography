# Inferring a movement price from phase

**Twelve routes from 0 to 13 identify both ends of one cancelled
pair and the signed cost of every edge.** Two pairs can give the
same conditional detector answers and still allow different moves.
[The clock comparison](CLOCK_PHASE.md) distinguishes the two cases.

[Calculation](electric_identity.py) · [Settings and answers](electric_identity.json).
Run `python -B -m model.candidate_laws.duet.openwave.electric_identity`.
The calculation uses exact integer identities and numerical detector
probabilities. It does not estimate rates from sampled histories.

## 2a · A phase reader that sees no prices

On L0 prepare a double at 0 and a vacancy at 13. On other homes
place the additional double and vacancy to be identified. All
remaining loads are single, prices 19, links blank and hands $e_4$
except for the probe. At 0 use the two launch quadratures
$(e_0+e_3)/\sqrt2$ and $(e_0+i e_3)/\sqrt2$ on repeated openings.

Move the additional double along a simple path avoiding 0 and 13
until it cancels. Call this the writing path. Select ready contacts,
work 3 and phase 4 for new singles. Ask face 0 with recipient 2, all
ready. The control preparations have no writer or two writers.
Then use one of twelve listed simple probe paths. At every step
give the moving double the next comparison on its own list with
its next neighbour. Require the specified transfers, through the
last cancellation at 13. Sum the work replies in the final reading.

At 13 form $X=P(0)-P(3)$ on the first quadrature and $Y$ on the
second. Compare $z=X-iY$ with the same probe on a blank opening.
If $p$ is the path incidence row in increasing edge orientation
and $e$ the signed readings after the face,

$$
z/z_{\rm blank}=\exp(-i\theta\, p e),\qquad
\theta=5/18.
$$

The [return calibration](RETURN_CALIBRATION.md) fixes the angle.
The price dependence of a ready filter is a common scalar. Each
link contributes opposite block phases which commute through the
turns. The displaced single is never interrogated again on the
path. The strict partner at 13 stays in the upper block, so its
joint sign acts as one fixed relative sign for the probe. The
two launch phases therefore extract the same complex contrast as
on the blank, rotated by the accumulated phase.

The paths have at most six edges. Each written edge has magnitude
at most one. A single path avoids 0, so at most three edges on
face 0 are written. A release requires all three aligned. It clears
these and writes the two others. Thus the net angle lies inside
$[-6\theta,6\theta]$ with no wrapping. The minimum blank modulus
is .31964. Even with each contrast in each arm uncertain by .01,
the total angle error is at most
$2\arcsin(\sqrt2\, .01/.31)<\theta/2$, enough to round
$-\arg(z/z_{\rm blank})/\theta$ to the integer reading.

## 1 · Why the endpoints are unique

Let $D$ be the signed incidence matrix. Subtract the first path
from each other path. Stack these eleven rows on the first
nineteen rows of $D$ to obtain a square matrix $M$. The checker
verifies the integer identity $MN=60I$. The path differences give
the first eleven components $u$ of $Me$. Cancellation gives the
remaining nineteen, $b$, by deleting the last entry of a vector
with −1 at the former double and +1 at the former vacancy. Allow
zero for a blank.

Since $60e=N(u,b)$, the contribution from $b$ modulo 60 must
cancel the one from $u$. All 380 ordered pairs and the blank give
different residues. This proves uniqueness without disclosing
either endpoint. It also gives the whole vector by integer division.

The program checks one shortest admissible writing path for every
one of the 306 ordered placements outside the two probe homes,
using the integer repair. Their lengths are at most five. Each
upper turn moves a ray by at most $\pi/12$ in projective angle,
so even five turns leave positive overlap with $e_4$. The detector
history used for writing has positive support. Six named settings
are checked directly with the full native phase instrument. Some
fixed-address matches are as rare as $1.47\times10^{-15}$ before
including the chance of those addresses under the lottery.

## 2b · A different reader tests the price

On separate copies use both probe signs. Approach each edge from
one end without crossing it. Start at 13 instead of 0 for edges
touching 13. Pay a different neighbour until the travelling price
reaches the floor. A move through a blank costs work and fails.
Clearing a unit link refunds work and succeeds for one sign only.
These thirty integer tests reproduce the phase reconstruction on
the one-pair and blank examples. They require the directed
approaches and the ability to drain the price.

For a free first move, prepare 0 at price 3, retain the writing
path and ask which proposal touches either 0 or 1 first. The
weight of the particular 0–1 load move is $13/250$ before
readiness. Observe the new work reading at 0.

| Writing path | Recovered ordered pair | Double moves | Vacancy moves |
|---|---|---:|---:|
| None | Blank | 0 | 0 |
| 1–2–3–4 | 1, 4 | .01881676 | 0 |
| 1–5–19–9–18–8–3–4 | 1, 4 | 0 | 0 |
| 4–3–2–1 | 4, 1 | 0 | .01881676 |

With **two pairs**, A writes $2\to1$ and $9\to19$. B writes
$3\to2$ and $18\to9$. The signed difference is a gradient
supported at 2 and 9. All twelve path sums agree and so do all
conditional terminal phase probabilities. Neither gives a
one-pair residue. The price test on 1–2 separates them. Their
acceptance rates can also differ. This ambiguity concerns the
conditional terminal reader alone.

This connects a sign to a transport cost and an interference
measurement. The chosen openings, charge convention, angles and
price law remain inputs. An identification with elementary
electric charge, a calibrated distance law and an independently
derived strength remain open for OW-01 and OW-20.
