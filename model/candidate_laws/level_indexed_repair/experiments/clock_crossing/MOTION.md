# What would the motion detector have to read?

On one complete Level 1 settlement, three readers place a lower bound
on how far a clock can depart from the longest possible elapsed time.
On an independently recorded bounded Level 202 release, a flat
interpretation with steady clocks requires at least one observer to
turn rapidly within a single tick. The two calculations use separate
Level-Indexed Repair v0.1 preparations. The final law remains open.

## 2b · Three readers in one settlement

Take [the muted opening with both switches at zero](README.md).
Call 13, 50 and 11 A, B and C. Each receives three payments. In the
order certified by matched tickets, the nine receipts are

    B₁  A₁  A₂  C₁  C₂  B₂  B₃  C₃  A₃.

They occupy positions 139, 178, 188, 190, 206, 207, 217, 218 and 220
on the paid path. Only their order enters the proof.

Consider a reconstruction in which a reader follows a timelike path
and each transfer extends a causal path from issue to receipt.
Let D be the supremum of possible proper durations between endpoints
of one tick and T the reader's own proper duration. Suppose D/T ≤ G
on every tick under study. Let H bound each reader's longest period
divided by its shortest. Write X, Y, Z for the three shortest periods
respectively and put R = GH. These are proposed physical readings.

* A₂ to A₃ contains C₁ to C₂ followed by B₂ to B₃.
* B₁ to B₂ contains A₁ to A₂ followed by C₁ to C₂.
* C₂ to C₃ contains B₂ to B₃.

One may follow the payments to each inner segment, stay with its
reader for that segment and follow the payments again. Thus

    R X ≥ Y + Z,     R Y ≥ X + Z,     R Z ≥ Y.

Eliminating X and Z gives R³ ≥ 2R + 1. Factoring out R + 1 gives
**GH ≥ (1 + √5)/2**. The number comes from this order of nine
receipts. No cell constant enters. Positive dwell in the connecting
legs gives a strict inequality. With causal legs of zero proper
duration the weak bound suffices.

### An exact test when a detector proposes unequal periods

Allow scale factors to differ between readers. Write their pairs of
proper periods as (x, p x), (q y, y), (z, r z), all positive. Suppose
each connecting leg contributes a strict margin to the enclosures,
as happens with positive dwell or with nonzero causal connectors in
flat space when comparing chords to the sum of inner durations. For these nine encounters, with
unrestricted turns and G ≥ 1, the three shapes are possible for some
choice of scales precisely when

    G³ p q r > G(p + r) + 1.

Necessity follows by substituting the last two lower bounds into
the first one below, in order from right to left.

    G q y > x + z,     G p x > y + z,     G r z > y.

For sufficiency choose y = 1. Start at z = 1/(G r) and x = (1+z)/(G p).
The strict test gives G q > x+z. Increase z then x slightly so that

    G r z > 1,   G p x > z + max(1, r z),   G q > x+z.

This is possible since r z starts at 1/G. The following construction
assigns auxiliary flat dates with all three stations returning to
their respective fixed positions at each receipt.

1. Give A₁ to A₂, C₁ to C₂ and B₂ to B₃ durations x, z and 1.
   Leave a small positive gap ε from A₂ to C₁ and from C₂ to B₂.
2. Place B₁ exactly G q before B₂. It precedes A₁ for small ε.
3. Place C₃ at max(r z, 1+2ε) after C₂. It follows B₃ and its
   interval is at most G r z for sufficiently small ε.
4. Place A₃ exactly G p x after A₂. The middle inequality puts it
   after C₃ for sufficiently small ε.

Keep positions closer together than the smallest date gap. All
successive contacts can then communicate. For a chord duration d and
a desired period T ≤ d, go out and back, spending half of d in each
direction at speed √(1 − T²/d²) in units with c = 1. Separate parallel
tracks avoid encounters. This construction allows velocity jumps.
It fits the nine comparisons alone.

Setting p = q = r = 1 gives the sharp infimum (1+√5)/2 for G.
For a fixed upper bound H ≥ 1 on each station's period variation,
the sharp infimum of GH is max(H, (1+√5)/2). Indeed G ≥ 1, and
p = q = r = H makes the strict test (GH)³ > 2GH + 1. With p = q = 3 and
r = 2 even G = 1 is possible. Thus using a different clock shape
changes the prediction on this one history. The
[two openings](README.md) test the same clock rule across histories.

## 2b · A bound on peak acceleration

Now assume a single flat chart in which all the connecting legs are
causal. Use the flat endpoint chord for D, which dominates the duration
of each connecting path. Suppose the future unit four-velocity is
absolutely continuous within a tick. Use proper time s and c = 1.
The speed along the unit velocity hyperboloid is the magnitude a(s)
of the observer's proper acceleration. Define two dimensionless limits

    T ess sup a(s) ≤ P,      ∫ a(s) ds ≤ K,      q = min(P,K).

A common change of units cancels. In conventional units divide both
acceleration expressions by c. The necessary bound on this tick is

    D/T ≤ F(P,K) = (1 − q/P) cosh(q/2) + (2/P) sinh(q/2).

Use F = 1 at P = 0. With only a peak limit, take q = P.

**Proof.** Let k be the actual total rapidity travelled, so k ≤ q.
Use the rest frame of the velocity reached halfway along this curve
by arc length. At accumulated length r the velocity's hyperbolic
distance to that midpoint is at most |r − k/2|. Its time component is
therefore at most cosh(r − k/2). The coordinate duration in this frame
bounds the chord from above. Subtract the time component from
cosh(k/2) and integrate the nonnegative deficit. Since dr/ds ≤ P/T,

    cosh(k/2) − D/T
       ≥ (1/P) ∫₀ᵏ [cosh(k/2) − cosh(r − k/2)] dr
       = [k cosh(k/2) − 2 sinh(k/2)] / P.

This step also allows intervals at constant velocity. The resulting
upper bound increases with k up to P, since its derivative is
(1 − k/P) sinh(k/2)/2. Substitution of q proves the claim.

The bound for one tick is attained in one spatial dimension. Spend
equal coasting durations at rapidities −q/2 and q/2, joined by a
uniform rapidity change at rate P/T for duration qT/P. Spatial
displacement cancels. This proves sharpness for a single segment.
Joining many such segments with prescribed encounters is a further
constraint. An ideal impulse has no finite peak bound.

## What an independent detector could falsify

Use the [packed intervals](../paired_ticks/BOUNDS.md) from their own
openings. If L is a lower bound on the largest separation divided by
the station's shortest period, every flat fit must satisfy

    H F(P,K) ≥ L.

H bounds period variation within stations. The periods can differ
arbitrarily between stations. For H = 1, at least one tick must exceed
the peak product below. Each row is a separate inference.

| Records used | L | Total rapidity limit per tick | Required peak product above |
|---|---:|---|---:|
| Three readers, Level 1 above | (1+√5)/2 | unrestricted | 3.5592 |
| Twelve readers, bounded Level 202 | 5.71911 | unrestricted | 7.5252 |
| All 1,976 common receipts, bounded Level 202 | 12.78763 | unrestricted | 9.6260 |
| Isolated grant 14, bounded Level 202 | 60.27511 | unrestricted | 13.3863 |
| Same grant 14 | 60.27511 | at most 10 | 42.6049 |

The [threshold tests](../../test_clock_crossing.py) bracket each
threshold to 0.0001 by rational bounds on the positive series for
cosh(x) and sinh(x)/x. The independent [contact verifier](../paired_ticks/bounds.py)
checks the inputs. The earlier total turn bound alone would allow
a total of 10 on grant 14. With that limit, a peak product of 20
would give F below 44.53 and fails the new test for steady clocks.

An independent motion instrument must bound missed turns throughout
each period. Compare the upper limits on H, P and K, including
uncertainty, against L on the same passages. A violation excludes
that combination of calibration, motion and flat geometry. It cannot
decide which assumption failed. No accelerometer, proper second,
curvature or particle mass has been read from the payments.
