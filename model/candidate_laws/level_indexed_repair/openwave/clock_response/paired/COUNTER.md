# Counting the units at Y from two local stopping positions

**2a and 2b · Level-indexed repair, bounded Level 202.** On the
[first openings][repeat], P's first missing F payment and H's first
repeated Y mark determine the number of earlier grants. **One bit
from H suffices** given P's record. For the 25 archived counts the
earliest common cutoff is 62. This is a retrospective reading of
the [56 releases][books].

| Placement a | P | H | F | Y | Opening grant g | H mark at 48 |
|---|---:|---:|---:|---:|---:|---:|
| 0 | 662994 | 662999 | 663005 | 662980 | 1 | 33 |
| 1 | 1728332 | 1728345 | 1727667 | 1727670 | 3 | 34 |

Supply g at F after its eighth receipt from P. After 48, admit j
units at Y with no intervening service. P makes one extra issue to
F after 49. The unused reserve stays outside until after the test.
The archive used 24 reserved units and initial holdings of 321 each
at P, H and D. The finite extension below assumes enough reserve
and continued full three-door service by these three through the
chosen comparison, with no other command. For any finite horizon T,
3T + 2 initial units each suffice. The extension is a deduction from
the payment rule. Larger preparations were not run.

## How to compare the records

H reads the latest Y number $m_t$ **on its t-th receipt from P**.
P writes $b_t=1$ if F pays in the intake containing P's t-th receipt
from H, zero otherwise. P issues to H once, H receives that
payment, H replies to P once and P completes its intake, in that
order in each group. The extra issue goes to F only. Hence H
already has $m_t$ before P can finish reading $b_t$. It carries
news available at P before that intake. The registration is Y
with H. Comparing their books later does not give P the mark in
its own journal. No common elapsed time is used.

Write $k=\lceil j/2\rceil$, $n=\lfloor j/2\rfloor$ and $e=j\bmod 2$.
P starts looking at 49. H starts with the mark at $49+a$ and
checks successive marks for the first tie. The positions are

$$
u=\min\{t\ge49:b_t=0\}=51+k,\qquad
r=\min\{t\ge50+a:m_t=m_{t-1}\}=50+a+n.
$$

Thus $j=u+r-101-a$. Since $n=k$ or $k-1$, H can supply only
the parity of $n=r-50-a$, without first learning u. Equivalently,
at P's first miss, $m_u-m_{48}=3+k+e$, so

$$
j=3(u-51)+3-(m_u-m_{48}).
$$

Here too the parity of the difference suffices with k known.
Even the earlier mark at $49+a+k$ gives a difference $3+k-e$.

**Fixed endpoint.** For $0\le j\le N$, $N\ge1$, put
$K=\lceil N/2\rceil$. At $T=50+K$ use $k=K$ if no miss has
yet occurred. Use $n=K$ if no tie has yet occurred. These are
the only possible censored values. The same one-bit answer
works. Counts $2K-2$ and $2K-1$ give identical P and H strips
through $T-1$, so this cutoff is minimal for these strips.
For $N=24$, 22 and 23 tie through 61. Each pair $2k-1,2k$
has the same entire P strip even with unlimited continued
ordinary service. Thus P needs the extra distinction when
both counts are allowed.

**H alone.** The increases after $49+a$ are one until the first
tie. H then reads $m_{r+1}-m_r=2e$, except when $a=n=0$, when
$m_{r+2}-m_r=2e$ instead. For the archived counts H's marked
prefix first separates all 25 at 62 and 63 respectively.

## Finite proof

Use the [two-register recurrence][wheel]. At the end of a group
track F and Y excess above the retained unit and their next door
indices, then the Y receipt count and its latest values at F and P.
Subtract $m_{48}$ from the last three entries. Y pays cyclically
up to three times using its excess. F then has two ordinary incoming
units, from P and D, and a third if Y answered. F pays cyclically
up to three times. The next Y excess includes F's payment to Y.
The one extra issue after 49 increases F's excess by one.

Y's only working exit is to F. A reply updates F's news to Y's
current count before F pays. A payment from F to P conveys that
news before the next P issue to H. No other route can beat it.
P is the sole common member of F's outgoing and H's incoming
lists. A detour from F to H takes at least four contacts by
lane parity. F issues at least twice each group, so even when
F skips P it pays P in the next group. The direct route then
arrives at H by the fourth contact. A tie leaves the same maximum.
This proves the one-group delay used in the replay.

For $j\ge2$ the seven entries just after 49 are

$$ (1,j-1,1-a,0,5-a,4-a,4-a). $$

Start instead with $j+2$. At 50 both Y and F complete a full
turn. The Y excess drops by two, both hands return and all
three Y numbers increase by one. This gives exactly the displayed
entries for j with the three numbers shifted by one. Subsequent
updates commute with that shift. Hence for $t\ge50$ the later
experiment at $t+1$ has $b_t$ and $m_t+1$ from the earlier one.
The inserted payment is a hit. The first two mark differences
at 49 and 50 for $j\ge2$ are $3(1-a)$ and $4-a$.
This extends the stopping positions, the ramp and both mark
formulas by induction. The [replay](counter.py) checks the base
cases 0 through 4. For P's longer strip it follows the paired
excesses and hands for 1 versus 2 and 3 versus 4 until the
joint tuple repeats, checking each payment. Inserting the same
hit preserves equality for all subsequent pairs.

As controls, the two second openings have $b_{45}=0$ in place
of 1. All six of their first misses violate the first-opening
formula. On the first openings even the complete archived
ordinary P payment words agree within the twelve adjacent pairs
at each placement. The count is a comparison of responses to
supplied purchases. It sets no phase, energy or time unit.

Run `python3 -IBS counter.py` for the targeted check. The
[acquisition][acquire] and [full replay][check] give the separate
service-order and settlement checks.

[repeat]: ../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/turn/mark_bill/transfer/fixed/leaf/repeat/README.md
[books]: ../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/turn/mark_bill/transfer/fixed/leaf/repeat/books.json.gz
[wheel]: ../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/turn/wheel.py
[acquire]: ../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/turn/mark_bill/transfer/fixed/leaf/repeat/acquire.py
[check]: ../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/turn/mark_bill/transfer/fixed/leaf/repeat/check.py
