# What would one mass partner tell us about electric charge?

**One coupling would be enough.** Within a single family of fifteen specified
particle labels, a nonzero mass pairing that preserves colour and electric
charge forces one weak product to be electrically silent. Observers can test
the resulting prediction by adding five deliveries in different combinations.
They find the predicted equality. Reading that equality backwards would
mistake a check of the [electric assignment](../../../SPEC.md#electric-seams)
for evidence of the coupling.

[Design](DESIGN.md) · [Five receivers](read.mjs) · [Readings](readings.json) ·
[Comparison](measure.py) · [Controls](comparison.json) ·
[Moment proof](Fifth.lean) · [One-entry proof and provenance](PAIRING.md)

[Can the other station supply the pairing?](REFERENCE.md) On a fresh comparison between 1 and 25, the neighbouring stock carries away the whole complementary weak count. The two stations together give a visible return. No measurement preserving the outside load produces the corresponding local coherence.

## The experiment

The [authenticated Level 1 chart](../contrast_routing/README.md) records the
conversion 10–11 at service rank 32. On the complete graph of 80 owners
and 105 enrolled links, use fresh copies with a double at 10, three
different colours at 0, 1 and 2, and vacancies elsewhere. Balance the
opening by routing one positive third from each colour to 10. The archive
provides the service and wiring. The preparation, comparisons and reverse
bookings are supplied here. Keep free propagation parked.

Owners 13, 8, 3, 18 and 5 receive from 10, 11, 0, 1 and 2 respectively.
Each receiver subtracts the opening on its link and checks the opposite
reading with the sender. On an independent copy the parent goes to 13
before any conversion and reads −3 raw units. For each of the four strict
terms make each of the 32 possible subsets of bookings once. The empty
subset reads zero. Count each subset once even when its sum duplicates
another. Compare the sum with the change across the boundary of all five
receivers. Undo the bookings and compare all 105 links and 80 holdings.
Every one of the 129 comparisons returned exactly. These are exact branch
calculations using the Collider kernel. There is no timing inference.

| Sum at the receiving ends, in thirds | −3 | −2 | −1 | 0 | 1 | 2 | 3 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Even number of bookings | 1 | 3 | 3 | 2 | 3 | 3 | 1 |
| Odd number of bookings | 1 | 3 | 3 | 2 | 3 | 3 | 1 |

This table is the same in every branch. A silent transfer toggles the
number of bookings between even and odd without changing the sum.

## Why the converse holds

For arbitrary real individual readings $a,b,c,u,v$, let $s_A$ be the
sum from subset $A$. The power sum $M_k$ counts $s_A^k$ positively for odd
subsets and negatively for even. Additivity is checked on every subset.
A term missing any variable cancels on toggling that booking. Thus the
first five differences, orders zero through four, always vanish. At degree
five the only surviving monomial uses all five variables. It occurs once
for each ordering. The [real-number proof](Fifth.lean) gives

$$M_5=120abcuv.$$

With three independently nonzero colour readings and $u+v=d$ from
the parent check, equality of the two lists forces one transfer zero and
the other $d$. This is an exact test on a fixed sharp menu. A noisy fifth
moment close to zero would not establish an exact null. No other lower
power sum of this signed comparison distinguishes the alternatives.

| Arithmetic control with parent −3 | Fifth difference | Equal lists |
|---|---:|---|
| Registered, either orientation | 0 | Yes |
| Quarters | 405/2 | No |
| Thirds | 240 | No |
| Halves | 270 | No |
| Halves with colours 0, 1, 2 | 0 | Yes |

The last case fails the colour check. These controls change the arithmetic
of the transfer, outside the released producer.

## How far the inference reaches

When the sum of all five readings is zero, complementing a subset changes
its sign and reverses its parity. One parity is then sign symmetric exactly
when the two lists agree. Dropping the empty reference from the even list
leaves ten pairs and five quartets. This is the proposed single particle
family in the [OPH exterior construction](PAIRING.md). Its first and third
moments vanish even for halves. Pooling it with its conjugate also hides
the failure at degree five. With colours 1, 1, 2 and weak readings 0, −3,
the two lists still agree, but sign symmetry within one list fails because
the full sum is nonzero.

The [pairing theorem](PacketPairing.lean) needs just one nonzero entry
with both labels in that same family. The 20 weight and colour-centre
candidates counted at the registered response are permitted index pairs.
They supply no such entry. On literal subsets, converting a letter into a
dual or producing a pair from vacancies changes the material load modulo
five. The repair and bookings conserve it. Extra full determinants cannot
supply the difference. This obstruction concerns that realization with
unchanged spectators. An effective pairing carried by additional measured
records would require its own test. The historical mass action supplied a
neutral background. The [source audit](PAIRING.md) explains that choice
and the distinction from a sharp two-site repair.

## Replay

From RER with a sibling Collider checkout, check the Level 1 source against
release 20261203-electric-seams-v1 when the observations directory is mounted.
The manifest digest is in [readings.json](readings.json). The first line
using the archive can be omitted when replaying the committed chart.

~~~sh
p=model/candidate_laws/reciprocal_seam/openwave/row_01
node "$p/contrast_routing/native.mjs" --archive "$OBSERVATIONS"
node "$p/chiral_response/read.mjs"
python3 -B "$p/chiral_response/measure.py"
python3 -B -m pytest -q -p no:cacheprovider "$p/chiral_response"
(cd Lean && for f in Fifth PacketPairing; do lake env lean -j 2 -DwarningAsError=true "../$p/chiral_response/$f.lean" || exit 1; done)
~~~
