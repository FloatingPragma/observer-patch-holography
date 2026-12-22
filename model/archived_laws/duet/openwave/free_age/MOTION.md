# Can motion change a sign's share of the stop?

**No assignment based only on the carried motion and clock history
can give a variable kinetic contribution to the corrected pair bill.**
This is a finite statement about the Duet candidate on L0 with three
spare halves. The final law is open.

The [matched work comparison](PAYMENT.md) finds a difference of two
whole work units on nineteen travelled stops. The [ledger](../../SPEC.md)
extends the corrected value to all stops considered here. We use
that extension where the matched transfer is unavailable. The new
question is whether keeping the order of every excursion and every
wait could reveal an energy missed by counting age and trips.

## 2a · What the holders retain

For each sign keep its initial home and, at every question touching
its current holder, the holder's ready or wait answer and the next
holder address. At a transfer the sender answers. Count the destination
from its next question. End just before the common strict stop. Its
two final ready answers are fixed. The resulting list gives the full
address sequence, bearings if calibrated from those addresses,
every rest interval, and both question counts and ready counts.
An arbitrary real function of this list and the sign is allowed.

Leave out prices, names of partners on stationary questions, phase
tags, the other sign's history, and external records. Use a single
energy assignment across the stated preparations. We require the
two contributions at a stop to sum to two. Any extra contribution
from recoil, controller or a changing field after the stated
subtraction changes the question.

The [reader](motion.py) checks all 6,144 [releases](release.json.gz)
from the [free phase experiment](README.md). Of 12,288 lists, 2,540
contain a move. There are 4,874 distinct signed lists with their
opening addresses. The lists cover 7,790 moves and 22,030 waits.
Two travelling lists can belong to the same stop. The address and
clock histories are identified without ordering remote comparisons.

## 1 · A comparison that fixes every list

Put opposite signs at neighbours $h,k$ on an otherwise single,
blank L0 opening. Allow three spare reserve halves. Each sign can
make any number of out-and-back trips to either of its other two
neighbours. These are the only possible moves before the stop.
One open unit link costs two halves. Another cannot open and a
single link cannot pay a face. After the first move the signs are
nonadjacent because there is no triangle. The next move must refund
that link.

Take any such list at $h$. The following comparisons are possible
while $k$ sees **no question** before the stop.

1. Give $h$ and each of its two other neighbours one spare half.
   For a stationary entry ask a neighbour other than $k$ to wait
   while the holder gives the requested answer. When away from $h$,
   use $h$ as this waiting partner.
2. On each outward and return entry use the moving load setting and
   two ready answers. After the return all prices and the blank
   writing are restored. Conditional hands can change. Every next
   ready and wait probability is strictly positive on all scores.
   At least one detector outcome has positive probability.
3. Stop on $h,k$. Also allow the immediate stop at the very same
   opening. Both lists at $k$ are empty.

Thus each finite list has the same energy as the empty list at that
home. This proof uses support, with no frequency estimate for a rare
word. In the archived 0–1 preparation the three halves already sit
on 0, 4 and 6. The argument applies directly at 0. For every list
that can occur at 1, use any actual compatible partner list at 0.
Its value is already fixed. This proves constancy separately for
both orientations at this one opening.

Across all adjacent openings, connect $(+,h)$ to $(-,k)$ on each
contact. The graph of 40 references is connected because the underlying
graph is connected with an odd cycle. On each edge their two values
sum to two. Hence a single offset $c$ remains, with values $1+c$
and $1-c$. The checker traverses this graph and runs the elementary
comparisons through the actual filters and payment code for every
directed edge and both signs. The wider comparison assumes the same
assignment across placements. The 0–1 archive alone cannot enforce
that extension.

## 2b · Consequence for a mass measurement

Suppose an independent calibration assigns one list rest and another
nonzero momentum $p$ in the same frame at the same home. If the
corrected sum has error at most $\delta$ on every relevant comparison,
subtract the two comparisons ending against the same untouched partner.
The energy difference is at most $2\delta$. For rest energy $E_0\ge0$
and a proposed positive signal speed $v$, the mass shell then requires

$$
v^2|p|^2=(E-E_0)(E+E_0)\le4\delta(E_0+\delta).
$$

For the exact ledger it would require zero momentum on both lists.
This excludes reading variable on-shell energy from these two shares
alone. It supplies neither a momentum calibration nor a rest energy.
A travelling internal oscillator can still keep the measured phase.
To test another energy account, measure the compensating work in a
separate receiver and calibrate recoil on the same excitation.

~~~sh
python -B -m model.candidate_laws.duet.openwave.free_age.motion
~~~
