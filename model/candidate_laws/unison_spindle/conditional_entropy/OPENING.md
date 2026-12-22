# Can all the gates miss a change in a region?

**1 · Yes, if the receiver keeps only the parity and the reversal at each
comparison.** On two complete Spindle spheres homes 0 and 19 read even
totals and no reversals at every contact. Their full journals distinguish
which region lost a vacancy and a double. The distinction matters for
[Stig Norland's stationarity test](https://github.com/StigNorland/OPH-investigations/blob/1b4acede33b34527b2a3ab08bbf78f1b4af7749d/docs/OPH-AUDIT.md#one-load-constraint-can-hide-another).

## Two active preparations

Use the 20-home sphere. Require 0 and 1 to meet each other first at both
ends, and likewise 10 and 11. Start all other homes with one unit each.
The region, in order, consists of 0, 1, 4 and 6. Choose one vacancy and
one double as in the table. The control splits them across the contacts.

| Seed | Region | First at 0 | First at 10 | Odd totals | Reversals | Active writes | Seal at 0 and 19 |
| ---: | --- | --- | --- | ---: | ---: | ---: | ---: |
| 33200 | 1111 | 11 → 11 | 20 → 11 | 0 | 0 | 1 | 7 |
| 88975 | 0211 | 02 → 11 | 11 → 11 | 0 | 0 | 1 | 7 |
| 466426 | 0111 | 01 → 10 | 21 → 21 | 25 | 11 | 4 | 10 |

These are selected examples from the ordinary opening, with different
ballots and noise. Each origin labels its first active write 1. Both
receivers reconstruct the same transactions on each sphere after
delivery. Count a contact once at its lower address. A reversal exchanges
two different loads at odd total. The control resolves one at the
first appointment of home 0.

**Why it works for every compatible order.** Both openings in the first
two rows start repair. At each chosen contact the two outgoing loads
are 11 for either coin. All other contacts see only singles, including
those that precede a chosen contact on disjoint homes. Thus all 30
comparisons agree in parity and reversal and the stop is identical.
The argument even allows the same ballots in both preparations.
The incoming loads and signed transfer identify the strict contact.
The two complete records remain distinguishable.

## What changes in the distribution?

**2b · Opening test.** Condition the ordinary independent openings on
total load 20 and fix compatible ballots. Count each exterior load
string once. Move probability t from the first full load string to
the second. Both are active and have probability
$5^{18}/13367193276457881$ each, so either sign of a sufficiently
small t is possible in this probability model. The all-single opening
stays at its original weight and stops before any gate. The law of
the entire parity and reversal record through the stop stays fixed.

For the regional marginal the first string contributes to 1111 and
the second to 0211. Summing over *all* exterior completions gives
25 times as much weight to 1111. Thus the first change of regional
entropy plus mean log completion count is $2\ln 5$ per unit t.
[Exact calculation and the alternative first seam](../../../../code/finite_screen_audit/README.md#what-the-first-comparison-can-distinguish).
Restricting the reference itself to a single histogram instead gives
zero slope. The slope concerns the full ensemble. Two selected runs
alone cannot estimate it.

**Which observation would decide the physical test?** First establish
that the probability changes are admissible on the same regional
records. Match each event to independently calibrated round trips and
angles. Require the resulting proper volumes to agree within their
errors across the two signs of t. Calibrate the gain η elsewhere.
If this regional entropy enters the fixed-volume balance, an independent
area survey must then give $A'(0)=-2\ln(5)/\eta$ for positive η.
A clock away from the centre could compare repeated signals on those
events. [Decision delays](../registration/PERIOD.md) enter separately.
The present readings supply neither the volume match nor the area.
They exclude using the parity and reversal record alone for this slope.

## Two pairs and one shared bit

**1 · 2b.** Can the two receivers distinguish changes in the way two
local records agree, even when each local list stays the same?
Require two disjoint strict contacts, each first at both ends, and
singles everywhere else. Order the contacts by their lower address.
Record + when that address gains a unit and − when it loses one.
These signs describe actual transfers. Neither contact reveals its
comparison coin.

| Seed | First pair | Second pair | Signs |
| ---: | --- | --- | --- |
| 4108 | 5–15 | 7–16 | − + |
| 12517 | 7–17 | 13–14 | − − |
| 50957 | 0–4 | 9–19 | + + |
| 174366 | 3–4 | 12–17 | + − |

The [four ordinary histories](two_pairs.json) were chosen for coverage.
Addresses and ballots vary. On each sphere receivers 0 and 19 agree on
the transfers of active write 1 at their respective seals 7. All contacts
produce two singles. The [fixed-order test](test_opening.py) also replays
all four orientations on the **same** appointments of seed 33200,
at 0–1 and 10–11. These are supplied load inputs to the comparison
kernel. They are separate from the four delivered runs.

At any fixed compatible appointments the four opening weights are
identical, each proportional to $5^{16}$. Both signs are fair and
independent in this conditional preparation. Keep only records with
matching signs. Either sign alone remains fair. The joint entropy
falls from $2\ln2$ to $\ln2$, while mutual information rises from
zero to $\ln2$. Both receivers can apply this filter to the pooled
records. The parity and reversal sequence cannot tell which cases
to keep. Its entries are all zero.

For a smooth comparison use $p(x,y)=(1+rxy)/4$ for signs $x,y=\pm1$
and $|r|<1$. The marginals stay fixed. Relative to the unfiltered
conditional preparation the joint entropy change is

$$
 -\tfrac12[(1+r)\ln(1+r)+(1-r)\ln(1-r)] .
$$

Its first derivative at zero vanishes and its second derivative is
−1. The matching filter is the limit $r\to 1$. Selection supplies
the correlation. The [complete history bound](INCIDENCE.md#what-changes-if-the-opening-varies-too)
explains the sign. Neither the filter nor these selected runs supply a
gravitating source.

## Must the pair have a chance to meet in the first pass?

**1 · No.** Start a set at the address of the vacancy and another at
the double. Follow the appointments in order. Whenever either end of a
contact is in a set, add both ends. This includes every possible move
or hold until the pair meets. A meeting would make the sets intersect
from then on. Disjoint sets after one pass exclude a meeting for every
choice of coins.

| Seed | Vacancy and double | First-pass reach from the vacancy | From the double | First-pass meeting probability |
| ---: | --- | --- | --- | ---: |
| 377 | 2 and 17 | 0, 1, 2, 3, 9 | 7, 8, 11, 12, 17 | 0 |
| 410428 | 0 and 10 | 0, 1, 4, 6 | 10, 11, 14, 15, 16 | 0 |
| 466426 | 0 and 10 | Includes 15 | Includes 15 | 101/1024 |

The first two rows were selected for disjoint routes. On seed 377 homes
0 and 19 read the strict contact on active write 9 and seal on write 15.
On seed 410428 they read it on write 4 and seal on write 10. The last two
rows have identical opening loads and different appointments. The
probabilities are conditional on those loads and appointments under
fresh fair comparisons. The [independent count](test_opening.py) takes
any ready contact from the local queues, follows both coin choices
and combines identical surviving positions. It counts each of the
2³⁰ words once. A second count keeps each complete sequence of outputs.
On the appointments of seed 466426 there are 329 first-pass histories.
Ten stop. Two reveal five signs, four reveal seven, two reveal nine
and two reveal eleven. Their unconditioned masses at this opening sum
to $2/2^5+4/2^7+2/2^9+2/2^{11}=101/1024$. The third run itself
settles on write 4.

The [settlement proof](../../../archived_laws/unison/SPEC.md) needs a positive chance of
a strict contact within a bounded **sequence** of passes. With all other
spare units held, one transfer shortens a shortest path, unless a strict
contact has intervened. The disjoint routes are compatible with almost
sure settlement.

## Replay

[Reader](opening.py) · [Receipts](opening.json) · [Tests](test_opening.py)

The SHA-256 digests of these independent Level 0 runs are

* [Five openings](opening.json) `42bcffb0aa9b2f6a9afb32dde0bfb9a07636db523cf893156091db7bc45d2395`
* [Two pairs](two_pairs.json) `4ce5f3c48a3cbcafaa344dec3b78c52f92b4a2cad29f95cd3c5509d57067f117`

The [Collider kernel](https://github.com/muellerberndt/large-defect-collider/blob/2e4aca55f721b4684cfa2fa7ae160d0feff015e3/docs/kernel/sphere.js)
ran each active pass. The [adapter](../law.py) checks a second legal
order in NumPy. From the repository root with that checkout in LDC run

```sh
m=model.candidate_laws.unison_spindle.conditional_entropy
python -m "$m.opening" --collider "$LDC"
python -m "$m.opening"
python -m "$m.opening" --two-pairs --collider "$LDC"
python -m "$m.opening" --two-pairs
python -m pytest -q model/candidate_laws/unison_spindle/conditional_entropy/test_opening.py
```

Both implementations reproduce the two saved files byte for byte here.
Across platforms compare the integer readings and verify each run's
seals locally. Analogue bytes can depend on the numerical library.
