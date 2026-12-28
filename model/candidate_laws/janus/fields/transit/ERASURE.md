# Can receivers restore the contact choices of missing homes?

**Janus v1 · 2a and 2b.** Yes, for a chosen quarter of the homes. Keep only the odd contact among the first signs sent and the odd contact among the first signs received. Give unanimity its own symbol. On both small spheres the observers recovered both symbols for every home in the [planned gaps](ERASURE_PLAN.md). No larger gap can always be filled from this detector. Even two missing neighbours can defeat it. The final law remains open.

[Decoder](erasure.py) · [Test panel](erasure_panel.py) · [Digests and counts](erasure.jsonl) · [Rank and controls](test_erasure.py)

## 2a · One choice from two triples

Use the [ordinary preparation](../../SPEC.md#preparation). At a home read the first sign $x$ on each of its three replies, and on the last page of each of the three receipts in its seal. Keep the two triples separate. On each triple write the slot of the different sign, or 3 for all alike. If the first triple gives a slot take it, otherwise try the second. Keep an unresolved mark if both agree internally.

Fix the opening directions, requests and all verdicts of positive joint probability. Each private pole and its negative have equal weight. Reversing the pole reverses both reports and preserves the verdict, hence the working direction and all later verdicts. The independent reversals make the first signs on the $3n$ directed contacts independent fair signs under this conditioning. A copy has exactly the same sign. The calculation uses the supplied symmetric probes of [Janus](../../MEASUREMENTS.md).

All four symbols of either triple are equally likely. The probability of choosing each contact is $1/4+(1/4)(1/4)=5/16$. The unresolved probability is $1/16$. Among deterministic selectors of these two triples that respect every permutation of the three contacts this is optimal. The four pairs of constant triples are fixed by every permutation. No individual contact is. An always successful, exactly uniform choice is impossible even without the symmetry restriction, since three does not divide 64. More generally, any bounded number of fair signs alone leads to dyadic probabilities.

**Which choices are independent?** On a set of homes whose induced contact graph is a forest the symbol pairs are mutually independent. Remove a leaf. Given both signs on the contact with its parent, each of the leaf's triples still has two independent fair signs. For either fixed first sign the four assignments of the others give the four distinct symbols once each. The two triples use disjoint remaining signs. The conditional law of the pair is uniform for every assignment elsewhere in the forest. Repeat until no homes remain.

Every centre and its three neighbours form such a star here. All four have choices with probability $(15/16)^4$. On a chordless cycle of length $k$, all homes lack choices with probability $2/2^{4k}$ for odd $k$ and $4/2^{4k}$ for even $k$, instead of $1/2^{4k}$ for independent homes. Indeed $4k$ directed signs touch the cycle. Unanimity of both triples at every home forces outgoing signs two homes apart to agree. One free sign remains for odd length, two for even. The [check](test_erasure.py) enumerates lengths five and six.

An independent uniform choice among three sides is just what the [integer tie experiment](../../../../evaluation/universes/PULSE_RETURN.md) needs for a side total. On a complete star these four choices are uniform conditional on availability. This gives one opportunity at each home. Janus never routes the bench's integer offers. Reusing the same marks on later exchanges, deleting unresolved trials or treating a loop as independent would require a different argument.

## 2b · Recovering a missing pair

Observers 19 and 79 use the contact order reconstructed from the [two seed 321 journals](../../records/books.json) by matching reciprocal prefixes. Keep these correspondences and the numbering of local slots across releases. Each home now publishes just two symbols. Erase every symbol of each listed home after settlement. No one supplies the underlying signs to the decoder.

Make two vertices per home, one for sent signs and one for received signs. Join the sending vertex at $i$ to the receiving vertex at $j$ for each directed contact $i\to j$. A vertex symbol determines its three incident signs up to common reversal. Choose one sign. Reading the symbol determines its two companions. A shared sign takes the calculation to the next vertex. Any disagreement on returning along another path detects an inconsistent comparison.

The doubled contact graph is connected since each chart is connected and has an odd cycle. Traversing an odd cycle lets a path switch between the two copies of a home. Therefore the full set of symbols determines every directed sign up to one common reversal. The set carries exactly $3n-1$ bits under the fair sign law. After erasing $s$ homes, at most $4(n-s)$ bits remain. Hence $s\le\lfloor(n+1)/4\rfloor$ for lossless recovery on all assignments.

The two masks attain this bound. The retained graph still connects the two copies of every retained home. And no two erased homes are adjacent. Every unknown vertex therefore has all three incident signs fixed up to the same common reversal, which leaves its symbol unchanged. An independent binary elimination on the differences from slot zero gives ranks 59 and 239 before and after the planned erasures.

**Two ways to break recovery.** Hide both ends of a directed contact. Reversing its two reports at both copies changes one missing symbol at each end and no visible symbol. In the other control, reverse just one end of a retained comparison on a loop, from 5 to 7 on the smaller sphere and 0 to 4 on the larger one. Every replay rejected the inconsistency. Only this specified corruption is tested. Erasure of a publication leaves the actual delivery intact.

## Held-out results

The [pinned Collider](../../pinned.mjs) and the [independent Python settlement](experiment.py) agree on the journal digests, signs, prefixes and batches of new seals. The 256 consecutive seeds per size start at 53600000 and 53700000 respectively. Every opening enters. The [receipt](erasure.jsonl) includes the SHA-256 of each panel's ordered replay lines.

| Homes | Pairs predicted correctly | First triple gives a slot | Slots 0, 1, 2 after both | Unresolved | Complete stars |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | 1,280 / 1,280 | 3,757 | 1,539, 1,643, 1,601 | 337 / 5,120 | 3,903 |
| 80 | 5,120 / 5,120 | 15,384 | 6,387, 6,417, 6,369 | 1,307 / 20,480 | 15,725 |

Recovery is exact for every sign assignment on the stated chart. The other columns are finite counts. Distinct homes have pairwise independent choice indicators under the ideal law, so the standard deviation of the unresolved fraction over $N$ home readings in independent releases is $\sqrt{15/N}/16$. Overlapping stars do not give independent trials. The seeded replays check the records. They do not certify independent randomness or persistence of a moving signal. The protocol supplies no proper time or mass.

~~~sh
set -o pipefail
d=model/candidate_laws/janus/fields/transit
python -B -m model.candidate_laws.janus.fields.transit.erasure_panel "$OPH_REPLAY_KERNEL" | diff "$d/erasure.jsonl" -
python -B -m pytest -q -W error --confcutdir="$d" "$d/test_erasure.py"
~~~
