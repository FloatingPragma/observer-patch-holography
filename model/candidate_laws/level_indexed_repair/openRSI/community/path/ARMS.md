# Twenty replies identify the three readers beyond P

**2a and 2b · [One release](README.md) · [Reply test](arms.py)**

At each payment to A, P asks whether A will reply before P next pays A. P keeps **only the first 20 yes or no answers**. From them and the prepared door order P predicts every later triple of last doors at A, B and C and the complete next trip through those readers. The [replay](arms.py) compares the forecasts with 808 recorded trips, including trips that never reach B. All agree. P uses no clock dates at the other registers.

A related question arose in the [two-current experiment](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/circulation/release/README.md). If only the sum of two arms' replies is available, can the buyer still learn the phases? The sum determines the unordered pair. One well chosen change distinguishes the order.

## A formula for a path of any length

Use a path of $n$ stations with three cyclic doors each. One entrance starts one unit of work at the near end. A return to the buyer ends the trip, as does any collector payment. Require no other work on that arm before this trip finishes. The [separation proof](README.md#why-trips-can-be-matched) establishes this condition for the three readers on the measured releases. For a longer path it is an explicit hypothesis.

Define $D_0=1$, $D_1=3$, $D_n=3D_{n-1}-D_{n-2}$, giving 1, 3, 8, 21, 55, 144. For some integer phase $0\le p<D_n$ the number of replies after $m$ entrances is exactly

$$
R_n(m)=\left\lfloor\frac{mD_{n-1}+p}{D_n}\right\rfloor .
$$

This includes the very first trip from arbitrary initial doors. For one station let $h$ be the position of the buyer's door among the next three issues, starting at one. Then $p=3-h$.

For the inductive step let $h$ again be the first buyer position and put $e=1$ if the next station's door comes before it, zero otherwise. At the near station the $j$th reply is issue $3(j-1)+h$. Before it there were $j-1+e$ payments into the shorter path. Every one of their replies has been spent by this issue, possibly on this very reply. Indeed the one moving unit either exits or returns to a different ready door. Thus the purchase number producing reply $j$ is

$$
3(j-1)+h-R_{n-1}(j-1+e)
=\left\lceil\frac{jD_n-p}{D_{n-1}}\right\rceil,
$$

where $p=(3-h)D_{n-1}-(1-e)D_{n-2}+p_{\rm tail}$. This lies in the required range since $h=1$ forces $e=0$, $h=3$ forces $e=1$ and either order works at $h=2$. Inverting the reply dates proves the formula. One entrance advances the phase by $D_{n-1}$ modulo $D_n$.

[At four stations under continuous funding](FOUR.md) a reply can miss the next purchase. The cumulative count then uses a shifted phase on the specified drive. The final count after clearing follows the formula above even when trips overlap.

## The shortest prefix

Write $u=D_{n-1}$ and $v=D_n$. Consecutive widths are coprime by the recurrence. For $t=1,\ldots,v-1$, subtract $\lfloor tu/v\rfloor$ from the cumulative reply count. This leaves the indicator of $p\ge v-(tu\bmod v)$. Every threshold from 1 through $v-1$ is tested once. The prefix therefore determines $p$. With any shorter prefix, two adjacent phases straddling an untested threshold still agree. Every phase occurs because advancing by $u$ visits every residue. This proves minimal length when only consecutive reply bits and the fixed door order are available.

On the three-station path the period has 21 admissible triples. The phase advances by eight, so each triple has its own phase. Even after a transient beginning the period has been reached by entrance seven. By entrance 21 every last issue is an actual recorded door. A has paid at least 20 times, sending at least six to B, which sent at least two to C. P closes reply 20 when it issues payment 21 to A. The reader calculates the subsequent phases, looks up the triples and generates all trips before opening any downstream book for comparison. It tests all 12 long single-source records. A separate enumeration checks the reply recursion on 4,665 starts through length five, allowing all door orientations up to cyclic relabeling.

## Several arms with the same length

Suppose each of $M$ arms receives one entrance per question, and only the sum of their replies is available. Subtract $M\lfloor tu/v\rfloor$ from the cumulative total. The answer counts how many initial phases exceed or equal the same threshold. Consecutive differences give the complete histogram, including repeats. The earlier indistinguishable pair shows that $v-1$ questions are necessary in the worst case. No passive sum can attach names to distinct phases.

With two distinct phases, suppose a controlled operation advances the first arm's phase by a known number of entrances, leaving the other alone. Compare the next total with the unperturbed forecast. The difference is the change in just the first arm's forecast. At length two the reply word is a rotation of 10100100. Advancing by two changes this word by $(0,0,-1,1,0,-1,1,0)$. Its eight rotations have different five-entry prefixes. Hence the buyer can pick a position within five attempts where the two candidate changes differ. One comparison there identifies the ordering. A shared phase needs no further question. The proof assumes a known origin and an exact shift after the operation. It does not establish a physical command implementing that shift.

Run `python3 -IBS arms.py`. It checks every ordered pair of two-station phases and compares P's forecasts to the original single releases.
