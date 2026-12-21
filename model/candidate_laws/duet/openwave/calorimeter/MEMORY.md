# Two questions after the trips have ended

**Receiver 5 answered 1,609 of 2,048 late questions correctly
(78.56%).** A single bit fixed before the question can give at most
75% on average if it is the only information available about the
message. A three-symbol classical memory with shared randomness can
reproduce all eight predicted probabilities. The restriction on
what the receiver can consult is essential.

This is a guided follow-up to the [free cancellation experiment](ARRIVAL.md).
It tests how much information the final comparison can read from the
positive hand alone.

## The question at home 5

Prepare the same L0 double at 1, vacancy at 5, upper hands and three
spare halves as in the free test. Draw a uniform two-bit message.
Each digit in the itinerary tells 1 to complete one trip to that
neighbour and back. All four messages make three trips to 0 and four
to 2. Repeat every refusal. After the fourteenth approved transfer
draw an independent fair question. Ask for the left bit by offering
1–5 at setting 0 or the right bit at setting 1. Repeat the same
offer until both are ready. Read tag 4 at 5 as one and every other
tag as zero. The scorer opens the message only to check the guess.

| Message | Itinerary | Predicted tag 4 at 0 | Observed | Predicted tag 4 at 1 | Observed |
|---|---|---:|---:|---:|---:|
| 00 | 0022202 | .02523 | 5/256 | .01975 | 2/280 |
| 01 | 0222200 | .52128 | 149/260 | .77165 | 192/247 |
| 10 | 0020222 | .63237 | 164/270 | .36993 | 100/248 |
| 11 | 2202020 | .96463 | 241/249 | .93183 | 224/238 |

The headings 0 and 1 are settings of the same receiver at 5.
There were 31,426 preparation offers. Across 2,215 terminal offers
5 counted 2,159 ready marks, including marks when 1 waited. Every
trial ended in cancellation and a local phase reading at 5.

## Prediction and comparison

Let $U_p(s)$ be the restriction of the native port turn through
$s\pi/6$ to the two upper levels. An excursion to 0 contributes
$U_1(-1)^2$, one to 2 contributes $U_0(-1)^2$. Apply those factors
in travel order to $e_4$, then apply $U_5(2y-1)$ for question $y$.
The squared $e_4$ component predicts the tag probability. All waits
and both work readings have scalar effects on this plane. The
[transfer argument](ARRIVAL.md#why-the-route-cannot-give-away-the-order)
applies to each itinerary. These rotations and the native analyser
are specified by the law. We selected the four itineraries for a high
predicted score before drawing any of the trial outcomes.

Averaging the eight success probabilities gives $p=0.7955373$.
For a device with a single stored bit before the question, fix any
shared random draw independent of the inputs. Each bit value specifies
one pair of answers. The two pairs can match at most two of the four
messages exactly. The other two each miss at least one question.
This gives at most six successes on the eight equally likely inputs.
Randomizing these strategies preserves the bound. The [verifier](memory.py)
enumerates every such answer table.

With $k$ correct out of $n$, the predeclared comparison was

$$
k\log(p/0.75)+(n-k)\log[(1-p)/0.25]>\log 100.
$$

The score was **6.570**. Under fresh independent questions and
messages, the probability of at least 1,609 successes under the
one-bit bound is at most $0.00008558$ by the binomial tail.
The bound applies to the average over inputs. Individual cells can
exceed it. This is a test on simulated measurements.

## Two ways a classical explanation survives

**Earlier records.** An observer with the guide at 1 could read out
both bits. Even the immediately previous partner gives the right bit
exactly. Store the left bit and consult that address to score perfectly.
The restricted comparison denies the transition and decoder that side
information. The [native final comparison](../../candidate.py) takes
the carried hands, local prices, loads, edge and setting. It does not
consult the guide.

In a paired control append six more trips via 0 before asking the
question. The last twelve approved addresses now agree for every
message. Since $U_1(-1)^{12}=I$, each predicted probability stays
fixed. With 27,665 extra offers and common original draws, **all
2,048 terminal answer lists matched exactly**, including waits.
This removes the immediate address clue. Older linked journals still
exist. The paired runs add no independent trials.

**Three symbols.** Draw a four-entry table independently of the
message and question. Entry $x$ names a pair of answers, encoded as
0, 1, 2 or 3 in binary. Each table in the [receipt](memory.json)
uses at most three distinct pairs. The sender can store the index of
the selected pair among those three. Read the requested bit from
that pair using the shared table. The nine nonnegative table weights
sum to one and reproduce every predicted probability in the table
above to numerical precision. They were constructed from the
predictions, without using the observed counts.

Thus for these eight **predicted tag frequencies**, three classical
symbols suffice and two fail under the stated restriction. This
does not count the memory needed to generate the full journey. It
does not exclude an unrestricted classical record model or establish
spin, photon multiplicity or a moving rest clock.

## Reproduction

Run from the repository root. The [generator](question.py) uses
separate seeded streams for the message, trips, delayed question,
final replies and extra trips. Each [trial](question.json.gz) stores
the message, per-leg attempts, question and terminal attempts.
Each attempt gives two ready bits followed by any work then phase
answers. The last phase answer on the final offer is the sole
argument to the guess. The [paired trials](padded.json.gz) use the
same format with twelve extra legs.

```sh
python -m model.candidate_laws.duet.openwave.calorimeter.question
python -m model.candidate_laws.duet.openwave.calorimeter.question --padded
python -m model.candidate_laws.duet.openwave.calorimeter.memory
```

## Release without a chosen encounter

In the [unrestricted follow-up](LATE.md), Duet chooses the detours,
duration and question. Receiver 1 answers 2,433 of 3,072 correctly.
A shared fair coin now suffices to construct the three-symbol model
for any upper-plane route.
