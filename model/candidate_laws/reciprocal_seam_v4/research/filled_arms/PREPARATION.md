# Can the holders prepare the occupied guide?

Five copies of a ten-holder path start with zero electric readings.
A controller sets up the alternating currents by comparing the cost of
a move. A second instrument asks only whether two loads separate.
After 384 such tests, about one attempt in 120 passes. Among the
accepted attempts the error in any probability relative to the signed
order in the [two arms](MODEL.md) is below 1.1 × 10⁻¹³.

The [release with disjoint contacts](CLOCK.md) tests what those
preparations buy. The phase and work comparisons disagree.

## How do the currents arise?

On each [track](source.py), root 0 holds a double. Roots 1 through 9 are
vacant. Each root has a near and a far side holder. Near holders 0 through
8 have colour 1 and far holder 0 has colour 2. A spare holder connects
to far holder 0. All other holders are vacant. No holder has more than
three neighbours.

Use the [strict comparison](../../../reciprocal_seam/electric.py) at 0 and
1. Keep all four outcomes of probability 1/4. Order the lower at 0 and
the upper at 1, then send the upper to the spare. A delivery exchanges
the ends of a path by successive full swaps and retraces all but the
last edge. Intermediate stocks return. Both ends of every link record
opposite changes. The [ledger test](test_source.py) checks charge minus
outward flux at every holder. The controller reads the opening and
the routing instructions before the coherent exposures.

Moving the lower from root j to j+1 changes the field f on that link
to f+3. In electric squares the difference is 3(2f+3), an odd multiple
of three. The range of prices over all stopping points is therefore
at least three. Equality forces all prices onto two levels three apart.
Every step switches levels. The fields must alternate between −1 and −2.
This argument covers integer fields for a single lower with fixed side
records. It imposes no energy minimum.

The controller minimizes that range on the first link and then on each
overlapping two-link segment. It compares zero, one and two colour
crossings. A single shared bit from the first track's collar breaks the
initial tie. Send colour 2 along the full path of far holders via the
roots. This contributes −1 to every root link. Where a second crossing
is needed, send the near colour to the next root's far holder, using
the vacant near holder at root 9. The parked fields enter every bill.

| Tie bit | First field | Swaps through settlement per track | Side squares | Total at even and odd stops |
|---|---:|---:|---:|---:|
| 0 | −1 | 60 or 61 | 16 | 37 and 40 |
| 1 | −2 | 65 or 66 | 22 | 46 and 43 |

The two bits have equal probability. No sign is discarded. Across all
512 patterns with one or two crossings, the minimum sum of the ten
bills is 265 with one crossing everywhere. The minimum peak is 34 and
its range is 12. The two alternating patterns give sums of 385 and 445.
The controller's preference for uniform mobility is a design input.
The units above divide by 108 for the v4 phase price. They omit the
work of the booking device and detector.

## How can a detector select a sign without reading track identity?

Send the five lowers to roots 0 through 4 in track order. Expose one
edge independently on each copy for one matched count. On each track
the two-position gate U has transfer probability p. With
g = π/4, d = ±1/72 and w² = g²+d² this gives p = g²(sin w/w)².
The other links contribute position-independent phases on the active
pair. Spectator phases are common to every surviving order.

Read the two total loads. Stop on either double arrival. When the loads
split, both staying contributes (1−p) det U and both crossing contributes
−p det U by two-dimensional unitarity. The split map on the 120 orders
is thus (1−p)I − pS after removing a common phase, where S transposes
the two labels. The two possible joint arrivals each have weight
p(1−p)|x+y|² for amplitudes x,y on the two orders with the same
spectators. The [scalar identity](Reading.lean) conserves their total
probability. Keep track and link records coherent within each split.

Use edges beginning at 0, 2, 1 and 3, in that order, for 96 passes.
Conjugation by the permutation signs changes each minus into a plus.
The uniform vector is then invariant on both sides. The initial sharp
order has squared projection 1/120 on it. For p = 1/2 the
[integer enumeration](separation.py) counts all 2³² swap choices in eight
passes. Translation by a relabelling permutes every row and every column
of the resulting convolution. Subtract the uniform projector. Its maximum
absolute row and column sums agree, bounding the Euclidean operator norm.
For the actual p the bound increases by at most 32 × 0.000068 by telescoping
the contractions. The [Taylor bounds](test_separation.py) verify
|1−2p| < 0.000068. The combined bound is

    r = 427758817631 / 6291456000000 < .068.

After twelve blocks the unwanted norm is at most r¹². Acceptance lies
between 1/120 and 1/120 + r²⁴. After normalization the pure-state trace
distance to the signed order is at most √120 r¹². This also bounds the
effect on any later event with a common independent apparatus.

The [independent replay](independent.py) keeps all 3,125 positions up
to each test. Each side ends about .49583333 of all attempts. Independent
fresh attempts cost 627.64 load tests per success on average, excluding
routing and reset. The chance of no success in 551 attempts is below
.01. A rejected trial can resolve every track and return its lower by
swaps. On the tree the restored labels and fixed boundary fix all fields.
The retained failure records preclude treating reset as free.

At zero exchange strength every test passes with the original sharp
order. Copying track identity after every split instead gives acceptance
[(1−p)²+p²]³⁸⁴, between 2 and 3 × 10⁻¹¹⁶. The detector selects a symmetry
sector. These readings establish no intrinsic fermion statistics.

## Which interactions can be removed?

Route the occupied roots to 1, 3, 5, 7 and 9 in order, rightmost first.
Each path swap acts on every track. A separate construction lets the
tracks move independently, allowing coincident positions. Any common
one-track unitary preserves alternating tensors. For the sum of the
one-track generators, hops into an occupied root cancel in pairs.
The two diagonal terms on an occupied edge sum to 2g. On a singly
occupied edge the surviving hop has coefficient −g and diagonal g.
This is exactly the [whole exchange](MODEL.md) restricted to signed
order. The electric and end prices agree term by term. The intertwining
also holds with an untouched reference.

The [test](test_separation.py) compares the sum on all 100,000 positions
against the reduced generator on a complex input and compares the
prepared release through count 57. This removes a joint interaction
for that sector, retaining the simultaneous exposure and end prices.
The two laws differ on sharp orders. The proof covers common one-track
operations and their generators. It does not implement the joint store
coupling or pay for the supplied apparatus.
