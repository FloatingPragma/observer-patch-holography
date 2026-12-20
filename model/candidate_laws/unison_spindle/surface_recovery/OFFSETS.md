# Which appointment belongs to which home?

**Receivers 0 and 319 can recover a relative report count from
anonymous local fragments.** A second question is how they
recognize a report when each holds a copy. Both use the same
opening comparisons on the [48 paired Level 2 settlements](COMMON_PLAN.md)
of Unison Spindle and Loom. The field record is identical in
the two laws. The final law remains open.

[Fragment design](OFFSET_PLAN.md) · [Reader](offsets.py) ·
[Measurements](offsets.json) · [Replay](README.md#replay)

## 1 · What is shared?

At each contact the two homes record the same two electric
opening readings. Take the difference from each home's side.
The signs oppose and the magnitudes agree. A reader can
compare the signs and the order of the magnitudes across
several local reports, discarding the values. The test permits
separate strictly increasing transformations of the magnitudes
at each appointment. Independent replacement of the opening
draws would remove the shared input.

## 2a · What the receivers get

Mix 320 fragments from each of 48 starts. Each fragment keeps
three local appointment streams in order. With eleven reports,
the first retained report has one of four possible positions
within the opening fourteen. With ten reports it has one of
five. Draw the position separately at each home. The bounded
window and the integrity of each fragment are supplied.
Hide the partners, origin, offset and all subsequent outcomes.

A possible pairing needs opposing signs and the same ordering
of magnitudes over the whole overlap. Check every allowed
shift. If an appointment has only one possible partner and
shift, every consistent assignment contains it. Remove those
two appointments and repeat.

## 2b · From common comparisons to relative counts

For each forced pairing from home A to B the shift equals
B's starting offset minus A's. Along a chain the sum cancels
all intermediate offsets. Check that the sum around every
cycle is zero. Within a connected component choose a report
origin and accumulate these differences. A common additive
constant is the only freedom left. Intersect the permitted
starting ranges and remove incompatible options. Iterate until
no option changes. The counts below are exact for the mixed
collection. A surviving option need not extend to an entire
assignment.

| Local reports | Readings | Initial options | Forced before cycle check | Forced after checks | Components |
|---|---|---:|---:|---:|---:|
| 11 | Signs and order | 23,258 | 23,016 | 23,036 | 48 |
| 11 | Order | 82,220 | 5,655 | 22,453 | 48 |
| 10 | Signs and order | 72,707 | 7,016 | 22,818 | 48 |
| 10 | Order | 3,453,643 | 0 | 0 | 15,360 |

In the first three cases each component contains 320 fragments
and the starting ranges even fix the additive constant within
the supplied window. The keys verify each forced pairing and
shift. With eleven reports and both readings, four completions
remain for the pairing and offset constraints alone.

**Additional comparison with the preparation count supplied.**
Each component must lie within one preparation. If the number
of nonempty components equals the number of preparations,
joining any two would leave a preparation unrepresented.
Exclude those pairings. With eleven reports and both readings,
this fixes all 23,040 pairs. With order alone ten pairs remain
unresolved. Ten reports with both readings also leave ten
unresolved. This extra check followed the four unresolved
pairs in the original comparison.

**Held load changes.** Match the other end's change to the
negative of the change at one end. On the eleven-report
comparison with the count supplied, all 224,754 overlapping
changes agree. Move the second end one report later and 31,599
of 201,714 comparable changes disagree. These are reciprocal
transactions. They support event alignment on the delivered
records. They supply no speed, elapsed time or light path.

## When both receivers have a copy

The [second reader](openings.py) compares three signs per
report, including contacts with no change. It keeps local
appointment order. Hide the home, preparation and starting
position and look for the string in the other collection.
Equal strings in different places leave a tie.

| Search | Reports | Strings | Strings tied | Starts too short |
|---|---:|---:|---:|---:|
| Prefix | 8 | 15,360 | 18 | 0 |
| Prefix | 12 | 15,360 | 0 | 0 |
| Any position | 8 | 1,211,840 | 84,711 | 0 |
| Any position | 12 | 1,150,400 | 14 | 0 |
| Any position | 14 | 1,119,680 | 0 | 0 |
| Any position | 18 | 1,059,840 | 0 | 2 |

**Why the risk bound tolerates stopping.** For the unperturbed
meter law, the common electric mean cancels in each difference.
With independent symmetric detector draws the three signs are
fair and independent given the prior reports and appointments.
For two distinct homes in one report that share a contact in
the same slot, the two strings cannot agree. If the common
contact is in different slots, condition on its sign. Two
separate comparisons must equal specified bits and the third
must agree across two independent draws. This costs a factor
of eight. Disjoint homes or preparations also agree with
probability one eighth.

With different starting positions in one preparation, each
successive later triple has to equal a triple already exposed.
Even overlapping strings therefore agree with probability at
most one eighth per report. This reasoning can be applied to
potential independent draws beyond stopping. Observing a
collision before either series ends is a subset of the
potential collision event. Conditioning on the measured length
would require a different argument.

For strings of length L and N possible starting places the
union bound is N(N−1) divided by twice 8 to the power L.
Use N = 48 × 320 for the twelve-report prefix and that number
times 512 for the eighteen-report search. Each bound is below
0.00172. The measured maximum length is 427. The fourteen-report
result is a count in this archive. The longer calculation gives
the stated risk limit at the [specified search budget](OPENING_PLAN.md).
The [counts and manifest digests](openings.json) retain the
short histories. Matching these copies uses common measurements.
The [surface test](README.md) instead compares preparations
with independent readings.
