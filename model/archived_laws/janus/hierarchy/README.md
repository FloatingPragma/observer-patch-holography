# Comparing the records in a causal past

[Research journal](../JOURNAL.md) · [Angle test](ANGLES.md) · [Historical construction](OPERATORS.md) · [Recorded results](../records/hierarchy/results.json)

**2a · What does 127 mean?** On the 80-home sphere, screen home 79
reads a final book at version 15. For seed 321 it can distinguish 127
different yes or no questions across the versions of its own journal.
Each question has a different pattern of answers over time. There are
only 15 answers per question. This is a count of distinguishable
questions, with no implication of 127 independent physical variables.

**2b · Which events?** Use the [order of replies, seals and
collections](../CAUSAL.md). The first three ticks are local replies.
Tick 4 seals them with incoming receipts. A growth tick adds seals.
Observer 79 reconstructs the contacts by matching reciprocal prefixes
in its final book. It then computes the earlier comparisons. The
replay checks those collections against every home. The calculation
is retrospective. It assumes successful identification of contacts
and gives no extra access at an earlier tick. Count each event once,
even when several paths deliver the same page.

## A single rule for the reader

Encode the two signs of a reply by $R_0=(X,Y)$, with 1 for negative.
Give a seal or growth event the empty value $00$ at this first step.
It introduces no fresh pair. A complete copy carries the identity
of the original event. We choose $++$ as the reference type for
comparisons. The results include three other choices.

For a word $z$ of length $d$ and each nonempty set $S$ of positions
ask a question. Is there at least one set bit, with all set bits
inside $S$? Call its answer $H_S(z)$. This is exactly membership in
the [closed subset](OPERATORS.md) indexed by $S$. The observer
counts how often the answer is yes in the event's causal past,
including the event. It saves the parity of that count.

$$
R_{k+1}(e)_S=\bigoplus_{a\le e} H_S(R_k(a)).
$$

Apply the same rule again to these words. This is an analysis of
recorded data. Janus sends no such vector to the next service.

For two input bits the empty pair contributes zero. The other three
types, in increasing binary order, contribute integers 5, 6 and 4
when the first coordinate is the least significant. Their XOR is
7. No single input returns 7. Three pages can. On one complete triple
the operation records precisely the two ordinary parities and
[whether the pairs all differ](ANGLES.md#what-the-receiver-marks).
Taking XORs of $X,Y$ and the verdict alone stays within two dimensions.

**Why this many questions?** A different way to read the same data
keeps one parity counter per nonzero type. To answer any later question
“did this type occur an odd number of times?” one must be able to
recover every such counter. If arbitrary type lists are permitted,
all combinations occur by including each desired type once. This
requires at least $2^d-1$ bits in a fixed length summary. The subset
tests attain the bound. This minimality is conditional on the
queries and the domain. A short or constrained history can cost less.
The OPH agreement axioms alone do not demand parity counters.

## Proof of the rank test

Order nonempty supports by size. The matrix taking exact type counts
to subset counts has entry $[T\subseteq S]$ in row $S$, column $T$.
It is triangular with unit diagonal over the binary field, hence
invertible. This also explains why a reader asking about a full
record can get more information than one taking the XOR of its bits.

Consider any set of events containing every predecessor of every
member. In a compatible order, the matrix $Z_{ea}=[a\le e]$ is also
triangular with unit diagonal. The array of exact type indicators
has one column per observed nonzero type. They have nonempty,
disjoint supports. Multiplying on either side by these invertible
matrices preserves rank. Therefore

$$
\operatorname{rank} R_{k+1}
=\#\left(\{R_k(e)\mid e\text{ in the chosen history}\}\setminus\{0\}\right).
$$

The statement applies to a full reconstruction, a causal past, a
union of pasts and the common past. A single home's ticks can omit
predecessors. For those ticks we eliminate the actual rows and
enumerate all 128 masks on the seven coordinates. Rank $r$ gives
$2^r-1$ distinct nonzero traces. Rank seven distinguishes all 127.
Rank 127 in turn permits $2^{127}-1$ parity questions on that domain.
At the following step the code uses only the observed type indicators.
The proof guarantees identical ranks and equality decisions without
allocating a vector of length $2^{127}-1$.

## Reading the results

The [five reference books](../records/books.json) and
[five further books](../records/hierarchy/books/) use ordinary Janus
openings. All replays use mixed ready order 2. A home number is a
screen number. Each 20-home book ends at version 9. Each 80-home
book ends at version 15. The [reader](causal_reader.py) uses
only seals and reconstructed order to calculate the results. The
[second check](verify.py) uses delivered batches, prefixes and exact
type indicators. The two readers work in different bases.

| Homes | Seed | Local traces | Tick rank 7 first reached | Common past $R_3$ | Receiver past $R_3$ | Full $R_3$ | Full $R_4$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | 321 | 127 | 9 | 28 | 62 | 77 | 139 |
| 20 | 881 | 31 | never | 29 | 60 | 81 | 140 |
| 80 | 321 | 127 | 8 | 60 | 124 | 127 | 987 |
| 80 | 881 | 127 | 11 | 59 | 125 | 127 | 986 |
| 80 | 20261224 | 127 | 11 | 52 | 122 | 127 | 980 |
| 80 | 20261225 | 127 | 9 | 59 | 120 | 127 | 981 |
| 80 | 20261226 | 127 | 9 | 57 | 126 | 127 | 984 |
| 80 | 20261227 | 127 | 8 | 54 | 124 | 127 | 987 |
| 80 | 20261228 | 127 | 11 | 59 | 125 | 127 | 986 |
| 80 | 20261229 | 127 | 10 | 63 | 125 | 127 | 993 |

Local traces count nonzero parity questions on $R_2$ for home 19 or 79.
The next column gives the first version where the prefix reaches rank
seven in the retrospective calculation. The last four columns are ranks. On 80 homes the common past has 320 events,
the designated receiver's past has 760, and the full reconstructed
order has 1,200. A large rank on the reconstruction need not be
available in any one causal past. The last column tests whether this
reader stops at the historical bound. It keeps distinguishing
additional records.

**Two observers of the same repairs.** On 80 homes at seed 321, home
79's first eight $R_2$ words in integer notation are
$0,96,36,63,50,91,20,28$. Seven independent words suffice to tell
127 parity questions apart. Seeing every possible nonzero word is a
stronger condition. On [a second execution](pasts.py) in descending
ready order 1, the [same book digest](../records/hierarchy/pasts.json)
returns. Restrict to each observer's own past before calculating
any comparisons. Both pasts include 760 events through version 15.

* Home 8 has all 127 nonzero words. Its $R_3$ has rank 127.
* Home 79 lacks words 3, 75 and 81. Its $R_3$ has rank 124.
* The common past has rank 60 at this step. Agreement on every
  shared event leaves different collections of events available.

The rank of 127 lets home 8 distinguish $2^{127}-1$ nonempty
parity questions on these 760 events. It does not give that many
observed answers or independent physical variables. On the seed
20261224 run no single past reaches 127, though the reconstruction
does.

**Controls and scope.**

* Delete the dependency arrows in the reader, keeping all sign pairs.
  Each event then contributes only its own type. The rank after the
  first step is at most three forever. Use only the verdict at each
  reply and every following rank is at most one. These are controls on
  the interpretation of the same records.
* The files give ranks for each choice of reference pair. They also
  give a second grouping under `grouped`. Count the three pair types
  other than $++$ by parity per author. Count the seven nonzero
  summaries by parity among all complete authors at a collection.
  This uses complete seals only and drops the incoming partial
  prefixes. The grouping can change the result.
* For independent uniform requests with ideal Janus draws, the
  unconditioned sign pairs are independent uniform draws. At any
  retained direction, reversing the request pairs equally weighted
  cases with opposite $y$ and unchanged $x$. Reversing the pole
  flips both signs at equal weight. This holds conditional on the
  earlier history. Thus even a source of independent fair signs on
  the same event order has the same distribution of these statistics.
  Keep the requests for a [discriminating test](ANGLES.md#recovering-an-angle).
* The counts do not specify why one should add ranks from different
  steps, select 137 as a physical coupling or stop at four levels.
  The [OPH map](../../../../extra/fine_structure_constant_derivation.tex#L130-L146)
  declares $\alpha_{\rm out}=(P-\varphi)/\sqrt\pi$. The
  [installed actuator](../../../archived_laws/hinge/native_patch.py)
  uses $P-\varphi$ to transmit signs. A parity calculation on decoded
  signs supplies no measurement of that detuning.

## Repeat the checks

Use the [model environment](../../../README.md) at the repository root,
with assertions enabled. The first commands inspect the saved records
and repeat the algebra. The last six regenerate the evidence with
6,912 complete prepared settlements, ten ordinary runs and one replay
under a different schedule.

```sh
python -m model.candidate_laws.janus.hierarchy.verify
python -m model.candidate_laws.janus.hierarchy.angles check
python -m model.candidate_laws.janus.hierarchy.operators
python -m model.candidate_laws.janus.hierarchy.encodings
python -m model.candidate_laws.janus.hierarchy.triple oblique
python -m model.candidate_laws.janus.hierarchy.triple aligned
python -m model.candidate_laws.janus.hierarchy.angles 0
python -m model.candidate_laws.janus.hierarchy.angles 1
python -m model.candidate_laws.janus.hierarchy.causal_reader
python -m model.candidate_laws.janus.hierarchy.pasts
```

The prepared experiments use assigned settings and poles, the native
actuator and the complete settlement and delivery routine. Their files
give the exact counts, weights and paired example. The ordinary runs
preserve the full seals and first arrivals. The result file gives
the book digests and hashes of the law, readers and reference archive.
