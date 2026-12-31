# How long before two clocks repeat?

**Under steady supply, the far end of a path misses one payment every 3, 8, 21, 55, 144, … turns, according to its length.** The proof below applies to every finite length. It allows unequal initial grants and either cyclic order at every site. A large grant can delay the rhythm for longer than the entire observation.

This calculation concerns level-indexed repair v0.1. The final law remains open. The [measured devices](README.md) run for a finite window on Level 3. The continuation used in the proof assumes external payment on every turn.

## 1 · Why the period cannot be a multiple of the predicted one

Number an induced path \(1,\ldots,d\). At site 1 one outside contact goes to collection and never pays in. Every other outside contact supplies one payment whenever its lane acts. The path has no other internal contacts. Each working site starts with at least one resident. A turn visits both lanes once. Consider only the payment directions and holdings. Supply is prescribed here. Labels and other pages have no influence on these variables.

Put \(Q_{-1}=0,\ Q_0=1,\ Q_j=3Q_{j-1}-Q_{j-2}\). On the eventual cycle each door of site i misses exactly \(Q_{d-i}\) payments in every \(Q_d\) turns. In particular **either external working contact at the far end** sees a word of least period \(Q_d\). For a single site use its two working contacts.

1. **A cycle exists.** Each visit spends up to three available units. Between visits at most three arrive. The reserve immediately after a visit never increases. Thus holdings and hands have finitely many possibilities when observed at a fixed lane boundary. Repeating the same inputs makes them eventually periodic.
2. **Every reserve drains.** The first site lacks at least one input on every visit. After its reserve empties it must omit infinitely many payments. If m payments are missed on one visit, the omitted doors are the preceding m doors in reverse order, starting just behind the initial hand for that visit. The new hand has effectively moved back m places. The omitted doors therefore make a continuous reverse cycle across visits. Every neighbour misses infinitely many inputs. Continue down the path. On the cycle each site issues exactly what it received in the preceding opposite lane.
3. **Mean losses fix a denominator.** Write \(p_i\) for the mean number of misses per turn on each door of i. The three means agree by rotation. Balance gives \(3p_i=p_{i-1}+p_{i+1}\) with \(p_0=1,\ p_{d+1}=0\). Thus \(p_i=Q_{d-i}/Q_d\). The far end misses once per \(Q_d\) turns on average. A cycle twice that long with irregularly spaced misses would give the same mean.
4. **Compare sliding windows.** On the cycle, at one lane take the next \(Q_d\) visits of each site in that lane. Form the signed difference between the total omissions at i and \(3Q_{d-i}\). At the next lane move the window forward one contact. Each site's three individual door differences, measured from \(Q_{d-i}\), have the same weak sign as its total difference. This follows because every three consecutive omissions use each door once. Each difference at the next lane is the sum of incoming door differences. The outside contacts contribute zero.
5. **The signs cannot oscillate.** In path order erase zeros from the lane differences and compress runs of equal signs. The next list is a subsequence of this one. Indeed choose one site from each next run and one neighbour sending a difference with its sign. Successive chosen sites are at least two positions apart. Their selected neighbours are in order and cannot coincide because a single site cannot send opposite signs. On a periodic sequence of lanes the compressed list must therefore be constant. If nonempty, take the leftmost site ever having nonzero difference. Its nonzero differences always have the same first sign. Yet the mean of its sliding differences over a period is zero by step 3. This contradiction proves that all differences vanish.

Each individual door count now equals its target in every sliding window. Subtract consecutive windows. Each door repeats after \(Q_d\) turns. The hands repeat too, since each site made a multiple of three payments, and the next receipts fix the available stock. The single omitted payment on each terminal door excludes every shorter period. This proves a period without assuming a unique transient or a common starting phase.

## 1 · A finite check before using the cycle

An opening must actually reach the periodic regime while the supplies last. The [five-site table](period.py) establishes this for the specified openings. A bound for other openings follows from the [outlet count identity](../crossing/OUTLETS.md). Give site i weight \(Q_{i-1}\), the selected final exit weight \(Q_d\), and normalize each hand correction to have minimum zero. Its range has width \(Q_i-Q_{i-1}\), the magnitude of the single downward step toward the heavier neighbour. The widths sum to \(Q_d-1\). Write R for the weighted stock above the residents at a fixed lane boundary and H for the sum of corrections.

External payments add \(Q_d-1\) per turn by summing the weight equations. At most one payment per turn leaves by the selected door. Hence after t turns
\[
  R_t+H_t\ge R_0+H_0-t.
\]
On the cycle the last lane to act has no reserve. The other lane B has at most three units per site above the resident. Thus entry requires
\[
  t\ge R_0-3\sum_{i\in B}Q_{i-1}-(Q_d-1).
\]
For eight sites with odd indices acting first and \(2i-1\) initial extra units, this is \(21982-1323-2583=18076\) turns. The [direct calculation](../../../../../../test_reply_clocks.py) checks lengths one through eight. For these eight-site examples the repeated configuration begins at turns 20,475 and 20,538. The period is only 2,584. These are calculations on the driven path, separate from the complete settlements.

## 2a · Read an interval without a counter total

On the short Level 3 device, 609 sees 520 omit a payment once per eight references from 560. At 542 the corresponding omission by 537 occurs once per 21 references from 541. Use the [two ticket routes](README.md) to identify appointments at these detectors for the same triple issued by 527. At each appointment retain just the position of the omission in the preceding eight or 21 reference readings, ending at the appointment. No directed ordinal, absolute credit, opening hand or start time enters the interval decoder.

Consecutive Q values are coprime by the recursion. An integer shift invisible at both ends must be a multiple of their product. Therefore, given the two pairs of positions and a guarantee of 0 through 167 elapsed turns, exactly one count fits. Widening that range by one makes 0 and 168 indistinguishable. For periods 8 and 144 the first ambiguity is already 144.

The [reader](terminal.py) checks this retrospectively on both short-device archives. Enrol triple 70 at 527 and compare with triples 70 through 238. The two terminal positions recover all **12,096** differences through 167 turns across 72 preparations, including the zero controls. In all 72 comparisons at 168 the pair repeats. The scorer checks the appointments in 527's book. Identifying which two windows to compare uses shared tickets. Only the local omission positions go into the decoding. A detector can make this comparison after settlement. These are overlapping windows on supplied instruments.

## 2b · Relation to the two-frequency clock

The [two-frequency theorem](../../../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex) uses an irrational ratio to exclude any common nonzero period. Here two **finite** periods suffice on a bounded range. Their ratio approaches \((3+\sqrt5)/2\) for successive increasing lengths by the characteristic equation of the recursion. Every finite pair still repeats. The measured observables are payment omissions. Identifying the duration per turn with proper time, or a frequency with the rest energy of a freely propagating species, requires further evidence.

Run `python -IBS terminal.py` here to check the pinned measurements.
