# How many local writes does a return take?

**2b · Shared events.** Homes 0 and 79 on L1 or 0 and 319 on L2 can
reconstruct a round trip of **commitment ancestry** after delivery.
A version at the relay includes an earlier root from 0 in its ancestry.
A later version at 0 includes that relay root. This gives a pair of
events on home 0's own journal. The counts cannot serve directly as
light ranges, even allowing a separate constant clock scale per home.

[Eight deliveries](manifest.json) · [Reader](journal_range.py) ·
[Offsets by relay ID](journal_range.json) · [Tests](test_journal_range.py)

## What is authenticated?

Take home 0's first active commitment as the start. Exclude the
initial header and all post-stop delivery and seal steps. Each
[active commitment](../../archived_laws/unison/versions.py) hashes its previous local
root, the three previous neighbour roots and the new local reports.
The [two inboxes](../../archived_laws/unison/observer.py) verify the endpoint copies,
terminal commitments and receiver seals. The reader independently
packs the active bytes and rebuilds the intermediate roots. Their
terminal digest must match the manifest. Authentication here means
consistency with these published commitments.

Mark the start. A new root inherits the marks of its four parents.
When a relay first inherits the start, mark its own new root too.
Find the first later version at home 0 carrying that relay mark.
The marks are bookkeeping on the recorded references. No extra
message was sent. Home 0 retains its own earlier root at every
write, so checking only for its reappearance would be meaningless.

**Control.** Flip one bit of the start digest in a separate replay,
holding every recorded payload fixed. Record the first changed root
at each relay. At that cut restore all roots except that relay's
changed root and propagate again. On every trial and relay the first
changed root at 0 agrees with the ancestry calculation, including
missing returns. Claiming the return one write early fails the check.
These are deliberately altered commitments, never additional data.

## Offsets in the active record

| Settlement | Last active | Outward hits | Returns | Longest completed lag |
|---|---:|---:|---:|---:|
| L1-6092 | 25 | 79 | 79 | 22 |
| L1-7092 | 6 | 39 | 9 | 4 |
| L1-8092 | 18 | 79 | 69 | 16 |
| L1-9092 | 9 | 69 | 28 | 8 |
| L2-6093 | 165 | 319 | 319 | 46 |
| L2-7093 | 87 | 319 | 319 | 46 |
| L2-8093 | 66 | 319 | 319 | 46 |
| L2-9093 | 44 | 319 | 315 | 42 |

For each settlement, index the JSON arrays **outward**, **round_trip**
and **rate_ticks** by relay home. Zero is the self lag at index 0.
Null means the event did not occur before the last active commitment.
Add one to a lag to get the corresponding local version. The witness
lists actual roots for the first ID attaining the longest return.

The first two lags equal \(d\) and \(2d\) whenever present, where \(d\)
is graph distance. Each new root can advance ancestry by at most one
edge and every edge imports the previous version. Induction gives the
whole ball at each step. In particular a start at any active \(b\)
returns via that relay exactly when \(b+2d\le T\). Different contact
interleavings respecting the local lists preserve these lags. This
only describes previous-version references. Within-write operations
have a [separate order](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/unison_tide/ORDER.md).

**Independent clock convention.** At home 0 subtract the [intensity
counter](TICK.md) at the start from its count at the return. For
relay 319 the lag is 26 writes in every L2 settlement. The four
counter differences are 19, 13, 16 and 10. On L2-6093 there are
17 nonself returns with no intervening counter tick. The tick
locations allow the comparison to be repeated from later starts.
Neither clock provides an independently measured duration of flight.

## A four-home check on using these lags as light echoes

Repeat with each neighbour as origin. All returns below occur by
write 5, including in the shortest settlement. In the order
\((0,16,3,4)\) on L1 and \((0,64,3,16)\) on L2 the full lags are

\[
\begin{pmatrix}
0&2&2&2\\2&0&4&4\\2&4&0&4\\2&4&4&0
\end{pmatrix}.
\]

Suppose a positive constant per origin converts them directly to
stationary round-trip times, with no added delay. In the
[spacetime paper](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex),
**prop:cap-echo** and *A sky from echoes*, reciprocity requires the
times divided by the local clock rates to be symmetric. Since these
lags are symmetric, the resulting conversion to central time must
be common. Let \(z>0\) denote the centre-to-neighbour optical
distance in curvature units. All three neighbours would have
\(q=\operatorname{sech}z\) and \(x=\tanh z\). Their pair distances are
\(2z\). The required cosine of every pair of bearings is
\((1-q^2\cosh(2z))/x^2=-1\). The three-by-three bearing matrix then
has eigenvalue −1 along the all-ones vector, impossible for a Gram matrix.

For Euclidean distances in any dimension the least possible maximum
relative error under common scaling is about **7.18%**. In units of one hop
write \(u_i\) for the three neighbour vectors. For error \(\epsilon\),
\[
12(1-\epsilon)^2 \le \sum_{i<j}|u_i-u_j|^2
=3\sum_i|u_i|^2-\left|\sum_i u_i\right|^2\le9(1+\epsilon)^2 .
\]
This gives \(\epsilon\ge(2-\sqrt3)/(2+\sqrt3)\), attained by a regular
triangle centred at 0. The test excludes only direct ranging by these
lags. A field signal with measured travel and turnaround, coarse
distances, or a different calibration requires a separate comparison.

~~~sh
python -B -m model.candidate_laws.unison_loom.journal_range
python -B -W error -m pytest -p no:cacheprovider -q model/candidate_laws/unison_loom/test_journal_range.py
~~~
