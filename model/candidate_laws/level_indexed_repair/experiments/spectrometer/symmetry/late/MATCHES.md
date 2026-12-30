# Same start, same two frames, different predictions

**For every one of the 25 rules two preparations give the same
pair of frames, yet the proposed weak pair predicts A up with
probability 1 in one case and 49/625 in the other.** This uses
one starting orientation and one final question. It removes the
[earlier requirement](FRAMES.md) of calibration on arbitrary
orientations.

[Plan](MATCH_PLAN.md) · [Reader and acquisition](matches.py) ·
[Witness books](matches.json.gz) · [Independent check](../../../../test_late_pulses.py)

## 1 · Substrate

Use [level-indexed repair v0.1](../../../../SPEC.md) on two new
complete spheres. The final law remains open. Use placement one,
opening four, ordinary priority and the [same two grants](PLAN.md).
After cold clearance and preparation, run all 924 orders of six A
and six B. Then give one AABB to everyone. No other intervention
depends on the order.

| Level | Seed | Readers | Preparation blocks | Start credits | Final credits | Distinct witness words |
| --- | --- | --- | ---: | --- | --- | ---: |
| 0 | 109031 | 0 and 11 | 8 | 254, 226 | 330, 289 | 34 |
| 1 | 109032 | 0 and 7 | 3 | 663, 657 | 778, 761 | 33 |

## 2a · Observer measurements

Each observer turns its own initial identity frame at every
contact using the same fixed [rule](FRAMES.md). Among words with
a common pair of final orientations take the largest difference
in the predicted A-up probability. The witnesses can depend on
the rule. For example, take one positive fifth turn on both
receipts and issues. Read each line before the common AABB.

| Level | Word giving 49/625 on W | Word giving 1 on W |
| --- | --- | --- |
| 0 | ABABABAAABBB | ABBABBBAABAA |
| 1 | AAABABABABBB | BBBAAABAABAB |

Group consecutive letters into pairs. Each AB adds one to the
power \(k\) of \(S=U_BU_A\), each BA subtracts one and equal
letters cancel. AABB leaves it unchanged. The [predicted return](BOUND.md)
is \((1+\cos(2k\beta))/2\). All 50 comparisons have \(|k|=4\)
against \(k=0\). The gap **576/625** is exact. A common forecast,
including a randomized answer with the same conditional distribution,
misses by at least **288/625** on one member. This is a worst-case
endpoint probability error for each fixed rule. It is distinct
from the per-command trace distance in the earlier test.

## 2b · Shared events

The two frames may be read jointly with **every new ordinary
report** after the block. The books identify both ends of each
working payment. Each witness has both dates propagated through
the component and two alternating direct exchanges after the
message. All counts, next doors, labels, pages, date registers,
direct reports and next lane agree across the retained words on
each sphere. Thus future ordinary contacts and frame updates
agree by [induction](BOUND.md). The earlier words themselves are
still different. No weak return frequency was measured.

### What changes if the observers keep one earlier reading per letter?

As a separate control give the readers the grant boundaries.
At 0 read the first payer in each interval. Bea gets B if she
pays first, A if she receives first. Indeed only the funded
worker can pay initially. A silent interval gives Bea no reading.
Across the 34 Level 0 witnesses, 0 reads all 544 letters including
the final blocks. Bea misses two, in different words. On Level 1
both read all 528 letters. They agree wherever both have an entry.
These are selected examples, with shared prefixes. The laboratory
supplies the boundaries. No observer clock for finding them has
been established. The [three-book comparison](UNCUT.md) removes the
boundaries with one additional observer and recovers both
previously incomplete words.

For this **finite** test a deterministic memory of seven values
is necessary and sufficient to calculate the two proposed return
probabilities from the measured letters. Announce the question to
the reader after the message and the common block. For the upper
bound start at zero and use

\[
 A:x\mapsto -x,\qquad B:x\mapsto 1-x\pmod 7 .
\]

After each pair the change is exactly the signed increment above.
The seven possible powers \(-6,-4,-2,0,2,4,6\) have distinct
residues. Use the announced question to read the forecast for
\(k\) or \(k-2\). The observers recover the same residue on all
65 complete pairs of books. The updates and forecast are a
supplied calculation.

For the lower bound the seven pairs of forecasts differ by at
least \(176/625\) in their larger coordinate difference, by
[exact enumeration](matches.py). Merging any two therefore gives
error at least \(88/625\) on some request. The bound assumes
one deterministic summary carrying all message information to
the reader. It does not bound the number of quantum levels or the
size of a stochastic encoding. The control demonstrates why
reproducing the forecast by calculation alone would leave the
physical action open.

### Reproduce

Run `python -IB matches.py` here to repeat the search and rerun
every retained witness with independent work reversed. Each
setting stores its opening, the number of common blocks, 25 word
pairs in incoming then outgoing exponent order, the retained
local books and a digest over the 924 terminal fingerprints in
lexical order. SHA-256 of the uncompressed archive is
`a7d904785282c79eeea6a1b732341ce802732d7d8d8619bf584eab52e6280fd7`.
Use `python -IB matches.py --read` for the books alone.
The tests also compose vertex permutations directly and apply
the two real matrices to the proposed doublet.
