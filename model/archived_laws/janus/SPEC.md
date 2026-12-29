# Janus v1 · rule and memory

[Overview](README.md) · [Scorecard](SCORECARD.md) · [FRAME](../../candidate_laws/FRAME.md) · [Comparison](law.py) · [Delivery](network.py)

**Observer prediction.** Home 1 asks home 0 for a direction. A page
carries two reported signs and one decision. If they disagree, both
homes record the disagreement, and home 0 uses the reversed direction
for its next reply. For fresh probes a qubit predicts even the two
separate signs on the [new page](MEASUREMENTS.md#the-full-page). The
observer can also read earlier pages. Those pages require a journal.

## Installed response

The supplied [native screen](../../archived_laws/hinge/native_patch.py) has 20 triangular
homes or 80 after one subdivision. Each has three neighbours in a fixed
local order, twelve vertex directions of an oriented icosahedron, and the
[Fold frames and overlap maps](../../archived_laws/fold/ARCHITECTURE.md). A direction is
an index in a shared chart. A pulse carries one signed direction through
the [two-column actuator](../../archived_laws/hinge/issued/actuator.py). The cells use
finite classical commands and readings.

The [Fold gauge proof](../../archived_laws/fold/GAUGE.md) applies to this actuator.
Applying the same generator on two copies preserves real linearity,
injectivity, skew adjointness, commutators and the inner action of turns.
The [coefficient identities](../../archived_laws/fold/instrument.py) and
[calibration](records/results.json) give dimension twelve and centre one,
144 bracket checks, 60 proper turns and 7,200 directed codes. Given the
compact simple dimensions 3, 8 and 10 up to eleven, the remaining eleven
dimensions [split as 3 and 8](../../../Lean/Screen/SMStructureAdequacySurface.lean#L179-L199).
This gives the Lie algebra of the installed response. The reported signs
alone admit other generators. A matter current needs its own test.

A simultaneous proper turn of the input, question and probe preserves
every dot product. The [enumeration](check.py) covers 103,680 rotated
triples. To compare individual samples transport the probe itself.
Reusing a random number after changing the order of the bins can select a
different probe. In [2,880 comparisons](records/frame_check.txt) the
same parent commands survive transmission on either half of a marked
seam. This keeps the parent clock and questions. Agreement between
independently settled parent and child journals is open.

## One exchange

Every home answers one request from each neighbour in order. The two
directions across a seam are separate conversations. For each reply the
author has a current direction $p$ and the questioner asks for $q$.

1. The author uses one private pole $u$ among the twelve directions,
   drawn with weight $|q\cdot u|/(2+2\sqrt 5)$.
2. It reports $x=\operatorname{sign}(p\cdot u)$ and
   $y=\operatorname{sign}(q\cdot u)$ in two separate signed pulses on $q$.
3. The questioner returns $w=xy$ on $q$. Of the two choices $q,-q$,
   only $wq$ gives the sign $x$ against that pole. The author takes
   $p\leftarrow wq$ as working memory.
4. Both keep the page $(x,q,y,w)$. The author also sends all its earlier
   pages in order, three signed pulses per earlier page. The questioner
   stores this prefix with the new page in a reserved slot for the author.

There are four pulses per decision and nine for the three prefixes
combined, 21 per author before delivery. The transaction is atomic and
reliable. Its questioner reads the two signs without consulting its own
current direction. This repairs a mismatch in two reports produced by
**one** home. The ability to reconcile conflicting readings produced
independently at opposite ends remains open.

## Preparation

The ordinary account supplies size, rule and seed. The local input
contains one opening direction and three fixed request and pole pairs.
In the probability calculation the opening and requests are uniform and
independent unless conditioned on. Ideal pole draws use independent fair
bits. The [interval sampler](law.py) accepts a prefix only when its entire
interval falls in a single exact bin. It terminates almost surely, with
no uniform bound on bits. The settlement bound below starts with a
complete input.

For replay, Python's Random stream labelled `two reports/{seed}/{h}`
draws the opening and three triples of indices, retaining the first index
of each triple as a request. The stream `shared probe/{seed}/{h}/{k}`
supplies 64-bit blocks at zero-based slot k. These deterministic streams
reproduce the examples. The probability proof assumes ideal independent
draws. [Controls](MEASUREMENTS.md) specify changes to the preparation.

## Settlement

**1 · Schedule and protection.** An author with a pending reply can
answer its next request. A home with three replies and three receipts
can seal them. Its first collection is its own seal. A home at radius
$r$ can extend its collection once every neighbour has reached radius
$r$ or stopped. Take the union with their radius-$r$ collections,
using the final collection of a stopped neighbour if necessary. Append
a fresh version on growth. Stop on equality.

By induction, the keys of a collection are exactly the homes within
that many contacts. Connectedness implies strict growth until every
seal is present. Each home makes three replies, one seal, at most $F-1$
growth moves on $F$ homes and one stop. The remaining budget of
$F(F+4)$ moves decreases strictly. A pending reply, then any missing
seal, then a live home of least radius supplies an enabled move whenever
work remains.

Two distinct ready moves commute. Replies write disjoint receipt slots
and read only their author's earlier replies and fixed inputs. A seal
already has all its receipts. Extensions read immutable earlier
versions, and a neighbour stopping leaves its last collection intact.
These facts give termination and local joining, the hypotheses of
[Newman's lemma](../../../Lean/ObserverPatchHolography/AbstractRewriting.lean#L97-L100).
They also protect all earlier records. Every legal schedule therefore
gives the same replies, receipts, seals and collections. A simulator
may choose any ready move. Its work indices have no clock meaning.

Exchanging two questions of one author changes the intervention.
[Home 0](records/schedule.txt) with opening 0 answers homes 1 and 5
with decisions $(+,-)$ in the prescribed order. Serving 5 first gives
$(-,-)$ by recipient. Across four preparations, 615 of 1,000 alternative
local orders changed the addressed pages.

## Observer versions

**2b · Which facts can another observer read?** The first three versions
are the home's own replies. The fourth seals its replies and receipts.
Version $4+r$ contains the radius-$r$ collection. Receipt slots wait for
the seal. Neither an arrival nor the final no-growth check advances the
clock independently. The [consensus order](FIELDS.md#consensus-order)
follows these dependencies.

The [FRAME memory test](frame_check.py) fails for the earliest versions.
On 20 homes with seed 321 an enabled schedule lets home 1 write v2
before home 0 writes v1. Changing the latter leaves 1's first two
commits unchanged. Its v4 distinguishes the change and v5 includes
home 0's full seal. [Both schedules](records/frame_check.txt) settle
identically for the same input. The contact-distance formula holds
between collections starting at v4. Renumbering those collections
would omit the three earlier readings.

Written records form a commuting algebra of functions of a book. They
can be reread jointly. [Probabilities for further questions](MEASUREMENTS.md#successive-questions)
describe the observer's predictions conditional on its information.
The supplied clock hand has exponent $v$ at version $v$, with phases
$\exp(-iv\pi g/6)$ for gaps $g=(0,1,1,\rho,\rho)$,
$\rho=(3+\sqrt5)/2$. These are the relative modular phases for weights
proportional to $3^{-g}$. The hand changes no reply. The commuting
record algebra itself has trivial modular action on its support.
Elapsed time and a field clock require calibration.

For a replay checkpoint retain the fixed inputs, current direction,
reply prefix, occupied receipt slots, seals, collections, version,
stop flag, frames and actuator. Only committed readings enter the
observer analysis. The [saved books](records/books.json) support
settled comparisons. Restoration of a live observer's accessible
information between arrival and sealing remains unverified.
