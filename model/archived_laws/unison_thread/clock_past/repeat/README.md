# A second ordinary sphere requires three spatial coordinates in the cone test

**2b.** On L3-1573001, the first previously settled ordinary
[Compass run](../../compass/PLAN.md), receivers **0 and 1279**
can each identify 37 hand readings with an exact 3+1D representation
of their contact order. No 2+1D flat cone chart can represent that
order while also reflecting every tested incomparability.

[Fixed search](PLAN.md) · [Two seals and compact signs](receivers.json)
· [Reader](read.py) · [All events, relations and coordinates](result.json)
· [Finite implication](../Dimension.lean)

## What the receivers can check

The [Compass manifest](../../compass/view/manifest.json) has SHA-256
`f5c13bd46eb49de4e24a8148ef5fea0c769d9d3b5db913cddaeaff6cc30b7864`.
The sphere settled after 622 active writes and 169 strict repairs.
Receiver 0 sealed at 670 and 1279 at 666. We checked each delivery
against its own receipt, all the words and slot identities against
the published [ranging packet](../../ranging/view/hashes.json), and
all 14,304 hand signs against one another. The two copies agree.
The full receiver check uses the earlier archive. No new settlement
was performed. The compact copy packs one bit per hand reading in
write and home order. The contact words determine which closes have
a reading.

Each origin counts $\pi/(6\log 3)$ per active write on the reference
clock. A vertex is a close after the three contacts. Reachability
uses every ordered contact, including unchanged loads and paths
through unread closes. The 1,194,240 contacts are opportunities for
communication. Taking the absence of a path as physical spacelike
separation is an additional assumption. Equal labels at two homes
carry no synchronization in the fit.

## Fixed selection and result

The plan fixed this archive and the search before running the
dimension test here. Other work had used this archive. The first
label, 20, had 75 potential sources and 3,626 candidate queries
under the [profile traversal](../find.py). Draw **93** selected
homes 377, 1144, 1202, 607 and 564. For each subset of the five
sources there was an actual reading comparable to precisely that
subset. Selection used the presence of a hand reading and the
contact order. The signs themselves play no role in selection or
in the fit. The remaining labels and fallback were unused.

Forward propagation on the slots and an independent [reverse
traversal](../certify.py) agree on all 666 pairs. The second
optimizer start gave integer coordinates. Squaring integer
differences directly verifies 216 timelike pairs in the correct
direction and 450 spacelike pairs. The smallest absolute squared
intervals are respectively 227 and 725 in the fitted coordinate
units. The lifted five-row determinant is 1,180,205,873.
The six-source check found no witness in 30,000 draws on label
20. That limited miss establishes no upper bound.

The [dimension theorem](../Dimension.lean) requires a common chart
where the causal cone test agrees **in both directions** with every
tested comparison. In that class the five sources require at least
three spatial coordinates, and the integer chart suffices on these
37 events. The coordinates fit all pairs together. There is no
held-out prediction of a range, a sign, motion or gravity in this
test. The result does not put the other events on the sphere into
the same chart or constrain a decoder allowing unrecorded causal
links.

## Reproduction

Use the [Thread environment](../../REPLAY.md) from the repository
root. The first two checks use only repository files. Numerical
optimizers can differ across platforms. The preserved integer
certificate is checked without optimizing again in the second test
of [test_repeat.py](test_repeat.py).

~~~sh
d=model/candidate_laws/unison_thread/clock_past/repeat
p=model.candidate_laws.unison_thread.clock_past.repeat
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -m "$p.read" | cmp - "$d/result.json"
python -m pytest -q "$d"
~~~

With the full earlier [Compass archive](../../compass/REPLAY.md)
also verify both receiver extractions.

~~~sh
python -m "$p.read" ../runs/thread-compass-157 | cmp - "$d/receivers.json"
~~~
