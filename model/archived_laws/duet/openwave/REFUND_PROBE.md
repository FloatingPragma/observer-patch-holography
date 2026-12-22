# Recovering signed work from third-party payments

**Observer 15 can distinguish two repairs with identical balances
at every home and identical total edge work around every pentagon.**
Observer 8 sees the contrast reversed. Two probes on the same
repaired preparation recover the signed passages on the ten
contacts. They predict forty work readings when movement is fully
funded.

[Native comparisons](refund_probe.py) · [Receipts](refund_probe.json)
· [Work calibration](CHARGE_UNIT.md) · [Circuit control](QUIET_PROBE.md).
From the repository root run
`python -B -m model.candidate_laws.duet.openwave.refund_probe`.

## 2a · An extra payment reaches 15

Start with blank edges and upper hands $e_4$. Alternate doubles
and vacancies around the cycle

$$
(0,1,2,9,18,13,12,11,16,6).
$$

Start with a double at 0. In preparation P each double repairs with
its predecessor. In S it repairs with its successor. The ten homes
start with $Q=3.5$ and end with $4$. Each pays half to its unique
neighbour outside the cycle. Give those ten neighbours $3$ initially,
so all twenty end at $3.5$. Only the two probes outside the cycle
differ from single load after the repairs. The five strict contacts
are hidden from the reader.

Use controlled opportunities. Repeat a question after any wait until
all its participants answer ready. Retain the waits on each home’s
list. Each ready answer advances its clock. Count completed questions,
including empty payments. Match the shared contacts in order at the
homes that take part. Each finite preparation has bounded prices and
strictly positive readiness at every score. Each question therefore
completes almost surely. The program checks positive branches of the
native instrument, including inserted waits. The payment conclusions
hold for all hand and detector outcomes because after readiness the
price and load decisions are independent of them. The setting, address
and retry policy are supplied. There is no frequency claim for the
ordinary lottery.

1. Put a double at 5 and a vacancy at 14 before the repairs. Move
   5→1. This leaves both at the floor of 3. Try to move 1→2 with
   the choice that would carry the double.
2. Complete one reserve offer 1→5 followed by one 5→15. Repeat
   that pair twice more. Observer 15 counts only the last three
   offers it receives from 5, excluding its earlier receipt from 6.
3. Interchange the probe signs with the same attempt to carry the
   sign forward. Repeat both trials with the source signs reversed,
   keeping the same five pairs. In these latter trials insert a wait
   at the lower numbered end before the test crossing and before
   each offer to the last receiver.

The opposite experiment starts at 17 with the other probe at 4,
tries 17→12→11 and relays 12→17→8. The table gives the halves at
the last receiver for the original source.

| Receiver | P, double | P, vacancy | S, double | S, vacancy |
| --- | --- | --- | --- | --- |
| 15 | 1, 1, 0 | 0, 0, 0 | 0, 0, 0 | 0, 0, 0 |
| 8 | 0, 0, 0 | 0, 0, 0 | 0, 0, 0 | 1, 1, 0 |

Reversing the source exchanges the double and vacancy columns in
each preparation. On 1–2 the earlier passage in P was 2→1. Undoing
it lets the new single at 1 receive $3.5+0.5=4$. It can send two
halves. A blank crossing would have to take half from a price of 3
and is refused. Adding to the previous passage costs even more.
The last receiver thus reads a mean difference P minus S of **+½**
at 15 and **−½** at 8 in work units, weighting both signs equally.
The same test works around all ten contacts. Only the two probe
positions change with the contact.

### Do the clocks supply an independent reading?

On fresh continuations ask **one** reserve question 15–10 after
the third offer to 15, or 8–3 after the third to 8. Use both first
answers before any retry. Only reserve contacts have touched those
hands, so they remain in the upper doublet. Let $b$ be one if the
receiver got both halves and zero otherwise. On a control return
the received halves to the relay first. Both clock prices then
read 3.5. The ready probability at each is
$p=\exp[(\gamma-3.5)/16]$.

When the two halves arrive, first move zero, one or two of them
from the receiver to the clock partner. On that split, with $n$
halves moved, the two rates are $p\exp[-(2-n)/32]$ and
$p\exp[-n/32]$. The joint ready probability is therefore
$p^2\exp[-b/16]$ for every allowed split including the blank.
The native probabilities give .89561401 on the control and
.84135150 for each funded split. The joint rate relative to the
control, averaged equally over probe signs, is .96970653 on a
written edge and 1 on a blank. Both clock pairs agree within
$10^{-12}$. Returning the payment removes the contrast.

The joint statistic detects the arrival without knowing its split.
At fixed arrival the price rule predicts it completely. It supplies
no independent distance or gravitational clock calibration.

## 1 · Why an averaged pentagon can miss the difference

For a settled pentagon with signed sum $d$, write two more unit
passages along consecutive edges in either direction. The next
completed [face comparison](../SPEC.md) pays

$$
 W_\pm = \max(0,2|d\pm2|-5).
$$

The equal mean is 0, ½ or 3/2 for $|d|=0,1,2$. When all three
probe homes are outside a strict matching, only the remaining two
homes on the pentagon can share a written edge. Twice the mean then
equals the original edge work around the face. This argument needs
a probe that can perform both movements and no intervening rewrite.

In the ten-cycle, the antipode shifts each home by five places.
The P and S edge costs differ with opposite signs on opposite
contacts. Faces 9 and 10 see no work. The other ten faces each
see one unit in either matching, with opposite signed sums.
Only faces 9 and 10 allow a path of three consecutive homes
entirely outside the source. Even permitting reuse of a repaired
home, averaging the two activations above loses the sign.

**Control at 8.** Give 3 an extra half at opening and place the
probes at 3 and 10. After collection, move 3→4→0 on the two
blank edges. Complete a question of face 0 paying 3, then make
three offers 3→8. The two halves arrive only on P with a vacancy
at 3 or S with a double there. Their equal average agrees across
the matchings. Keeping the probe sign would distinguish them.
The two preparations agree on the totals. Their complete records differ.

## 2a · Recover a whole matching on one preparation

Use reserve 19 everywhere. On any subset of the L0 homes, make
a matching of disjoint strict repairs starting with blank edges.
Keep two distinct homes outside that subset for the double and
vacancy probes. All others outside are singles. The source set is
known. The partner assignments and the initial directions of the
repairs need not be disclosed.

Take an ordered contact $i,j$ in the source set. Write $x$ for its
original passage, positive for a double sent from $i$ towards $j$,
negative in reverse, zero on a blank. For each probe sign $t=\pm1$,
record one bit $B_t$ as follows.

* Take a shortest path from that probe to $i$ avoiding $j$ and
  the other probe. Deleting any two homes leaves maximum distance
  six, checked for every pair on the supplied contact graph. The
  path is simple. Each new crossing costs at most 1.5 per end
  since each untouched edge carries at most one unit. Thus the
  passage is affordable and the tested edge stays untouched.
* Let $r$ be the last neighbour before $i$ on that path. Complete
  forty reserve offers $i\to r$. The traveller starts at 19 and
  can gain at most half per step, so at most 38 offers pay.
  The remaining empty offers confirm the floor. Try $i\to j$ in
  the moving setting for $t$. Match this trial between the fortieth
  and forty-first offers using $i$'s list. The **only** reading
  used for $B_t$ is whether $r$ receives that forty-first half.
* If paid, return that half and reverse the move from $j$ to $i$.
  Undo each successful drain payment, then retrace the approach
  with the same sign. On a refusal only the drain and approach
  need undoing. A reversed move exchanges prices back and negates
  the edge debit. Each prior valid price is restored, and the
  alternative to moving is a hold. Hence every reversal is
  affordable. Loads, prices and edges return exactly. Hands, ticks
  and histories continue to change.

For the forward move the total edge cost is

$$C_t=(x+t)^2-x^2=1+2tx.$$

The incoming sign at the floor can move only on a refund, $tx=-1$.
Then the departing sign arrives with $3.5$, and $i$ receives the
old price at $j$ plus half. It can pay $r$. Thus

$$
 x=B_{-}-B_{+},\qquad x^2=B_{-}+B_{+}.
$$

This proves recovery of every edge of the specified matching,
including its orientation relative to the two probes. Edges outside
the set are blank by preparation. The executable keeps 5 positive
and 14 negative for a complete scan of the ten-cycle per matching.
It checks restoration after **every** trial. The actual source
assignments, divergence and edge inventory are compared separately
for audit. No edge label enters the two-bit decoder.

**Independent cost reading.** On a separate continuation from
each approach, omit the drain and make the same load comparison.
Both incoming prices now cover every outcome. Subtract the two
outgoing reserves from the two incoming ones. Across the two
matchings, ten contacts and two probes, all forty costs are the
predicted −1, 1 or 3. This uses another detector on the same
instrument and exact half-unit prices. It tests the implication
within the law. An experimental error model for physical payments
is still missing.

## 2b · What the readings identify

These observers can agree which pairs stored work and which way a
later sign can move. An account using just the home balances and
pentagon totals would give equal receipts. A memory at the endpoints
that retains the joint passage and pays on demand still fits. The
readings do not locate work along a physical segment or calibrate a
radius. Each intervention is ordered by local records.

**OW-01 and OW-20.** The unit bound comes from the preparation.
This comparison recovers signed work after cancellation. It cannot
identify an elementary electric charge, exclude fractional charges
in general or derive a physical inverse-distance law. The
[range comparison](RANGE_TEST.md) and
[independent potential prediction](DIPOLE.md) remain separate tests.
