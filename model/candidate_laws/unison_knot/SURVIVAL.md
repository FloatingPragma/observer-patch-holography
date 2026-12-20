# Which encounters can leave two hands unread?

**Both hands from a vacancy meeting a double are read at the
close of that write.** A meeting of two vacancies or two doubles
can leave both hands available on a later write. The distinction
uses the load words and the active read rule shared by Relay and
Knot. The measurements below are from the original Relay runs.
They select a preparation for [Knot](PLAN.md).

[Finite proof](Survival.lean) · [Reader](survival.py) ·
[Controls](test_survival.py)

## 1 · Follow each transfer to the first active read

Orient a comparison from the current home of a hand. Call the two
incoming loads $x,y$ and the outputs $u,v$. Both are between zero
and two, $u+v=x+y$ and $|u-v|\le1$. When $x=u$ the hand stays.
Otherwise the two hands cross, including on a strict repair
$\{x,y\}=\{0,2\}$. The [active detector](../unison_thread/law.py)
reads and resets a hand if its final home changed load at least
once in this write and ends with a single.

A strict repair leaves two singles at changed homes. At every
later contact involving one of these hands, either it stays or it
crosses onto a single at a home that just changed. The property
survives any number of contacts in the write. Apply **strict_read**
in each orientation. A hand reset on a single cannot return to a
vacancy or double while this transfer rule holds.

Conversely a hand on a vacancy or double retains its load at every
contact short of a strict repair. It cannot trigger an active read
earlier, even when it moves. See **no_read_before_strict**.
These lemmas concern a hand's own path and local read. They do
not imply that information shared with other hands is lost after
one read. Separate delivery and seal measurements are outside this
count.

## 2a · The records before Knot

Use all four [ordinary Relay panels](../unison_relay/latency/wake/read.py),
202612220 through 202612603. Their loaders check the receipts and
all twenty deliveries per settlement. A reader at home 0 can
follow the reported transfers after delivery. Use each origin's
ordered contacts and active closes with reference interval
$\pi/(6\ln3)$ per write. The 384 settlements contain 1,430 active
writes, including 43 starts with no active write. Both incoming
hands in all 707 strict repairs reach an active read at that close.

Count **encounters**, including repeats of the same pair. Start
with one path identifier for each opening vacancy and double,
following it through exchanges until its first active read.
Identifiers are inferred from the movements. They are absent
from the detector input. An encounter is a comparison between
two vacancies or two doubles. Of 384 starts, 212 had at least one.

| First active reads for an encounter | Count |
|---|---:|
| Neither path read before settlement | 220 |
| Just one path read | 237 |
| Both read, at least one on the encounter write | 57 |
| Both read on strictly later writes | 96 |
| Total, 354 vacancy pairs and 256 double pairs | 610 |

Of the 96 later pairs, 94 reach different homes. Fourteen pairs
reach two detectors on the same later write. In nine of these,
neither path participates in any other equal-defect encounter.
That stricter selection spans seven starts. Repeated encounters
could cancel the proposed joint sign. The raw counts are neither
independent trials nor counts of entangled pairs.

## 2b · Why choose 202612593?

Among the nine isolated cases, only this one has no other
equal-defect encounter anywhere on its sphere. The vacancies meet
on 6–15, word 0, on the first write. One goes 6 → 16 → 11, the
other 15 → 5 → 1 → 2. On write two they meet doubles and reach
their first reads at 12 and 3 respectively. Their [appointment
and transfer records](test_predict.py) give those endpoints
before using the values of the signs. If the joint phase also
acted on strict repairs it would add two further partners here.

The reader recovers the same paths by reversing the order of
service of independent contacts and replacing signs by read
presence alone. A false early read and a lost terminal read
each fail the check. Three graph steps separate 12 and 3.
Neither that distance nor matching write numbers establish
physical separation, absence of communication or independent
choices. New settled histories are needed for the [two detector
prediction](predict.py) with the changed interaction.

From the repository root use

~~~sh
python -m model.candidate_laws.unison_knot.survival
python -m pytest -q model/candidate_laws/unison_knot/test_survival.py
cd Lean && lake env lean ../model/candidate_laws/unison_knot/Survival.lean
~~~
