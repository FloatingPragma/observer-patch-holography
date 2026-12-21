# Which contact at 13 still carries a reading?

**At settlement, two contacts from 0 fix the entire signed record.**
The [writer census](../writer/README.md#why-the-measurement-window-matters)
already found six stable fields at this separation. Here an independent
integer certificate gives the prediction for the [two-sign launch](launch.py)
and a control for taking the reading too soon.

## 2a and 2b · Read the two ends separately

Start [Duet on L0](../../SPEC.md) with blank contacts, loads $1+t$ at 0
and $1-t$ at 13 for $t=\pm1$, all others single, and 17 reserve halves
per home. Each home counts ready answers and keeps the order of all
questions, including waits. Match shared events across the 20 lists.
Use a consistent cut, including every predecessor of any included event.
The settlement condition is single loads everywhere and absolute signed
contrast at most two on each pentagon. Once certified, both conditions
persist and the signed readings stay fixed. The theorem is conditional
on reaching that cut.

Multiply the signed contact readings by $-t$. Read a positive unit from
the lower to the higher home label and a negative unit in reverse. Home
0 identifies its one nonzero contact. Its neighbour identifies the next
one. Predict which neighbour observer 13 will report on its own list.

| Start | Complete path | Neighbour of 13 |
|---|---|---|
| 0–1–2 | 0–1–2–9–18–13 | 18 |
| 0–1–5 | 0–1–5–19–14–13 | 14 |
| 0–4–3 | 0–4–3–8–18–13 | 18 |
| 0–4–7 | 0–4–7–17–12–13 | 12 |
| 0–6–15 | 0–6–15–10–14–13 | 14 |
| 0–6–16 | 0–6–16–11–12–13 | 12 |

All other contacts read zero. Each path costs five whole units in
squared readings. The conserved opening bill is $20(17/2)+2=172$,
so the reserves on this cut must total **334 halves**. This path
describes the settled readings. The signs can have travelled via
different homes. The proof assigns no probabilities to the six paths.

## 1 · Why the list is complete

Let $D$ be contact incidence, positive at the lower end. For the
normalized record $e$, [continuity](../CUT.md) at single loads gives
$De=\delta_0-\delta_{13}$. Orient the twelve pentagons as columns of
$C$ so they oppose one another on each shared contact. The gain
$2|(C^Te)_j|-5$ on face $j$ makes stability equivalent to
$\|C^Te\|_\infty\le2$.

Take the first path in the table as $v$. Delete the last column of
$C$ to obtain $Z$. Every integral solution is uniquely $e=v+Zx$
for $x\in\mathbb Z^{11}$. Indeed the connected contact graph gives
$\dim\ker D=30-19=11$ and $DC=0$. The entries of a face combination
are signed differences of adjacent heights. The connected dual graph
therefore gives rank eleven, and fixing height twelve at zero forces
all heights to be integers whenever the differences are integers.

The [checker](residue.py) verifies an integer matrix $W$ with
$WC^TZ=60I$. A numerical inverse only proposes the entries. Subtracting
a row median tightens the bounds and preserves this identity because
the oriented faces sum to zero. Write $b=WC^Tv$ and
$a_i=2\sum_j |W_{ij}|$. Since $60x=WC^Te-b$, it suffices to enumerate

$$
\left\lceil\frac{-a_i-b_i}{60}\right\rceil
\le x_i\le
\left\lfloor\frac{a_i-b_i}{60}\right\rfloor .
$$

Of [139,968 tuples](residue.json) exactly six pass the contrast test.
The checker recovers each whole vector from its path and checks the
contact distance from 0 to 13 is five.

## Control · Read at cancellation instead

Take $t=-1$ and launch phase zero. Condition on admitted moves along
0–1–2–9–19–14–13 with cancellation on the last comparison. The native
instrument gives this sequence positive probability. Every load is
single, yet the cost is six and 13 reads contact 14 despite the start
0–1–2. A paid release on face 1 credits home 1 one whole unit and
leaves contact 14. A release on face 8 instead credits home 9 one
whole unit and leaves contact 18. Both settle. This is why the
prediction needs the face condition.

Run `python -B -m model.candidate_laws.duet.openwave.flight.residue`
from the repository root.
