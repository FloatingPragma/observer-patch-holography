# The first payment decides which answer can leave

**2a and 2b · Ordinary service, whole Level 4 and two bounded Level 202 collars.** An experimenter can ask either of two binary questions of the same quiet preparation. At credit one the selected exterior reader gets the answer on a real payment. Even if every exterior observer pools its records, it cannot also learn the other answer on that run.

This restriction concerns observers outside the two source stations. U and V each have an [opening record](../../../../../../../../../../engine.py) containing their own labels. Pooling those two records reveals both answers immediately. The distinction matters when specifying who can perform a measurement.

**A second measurement.** Two such pairs give a [relative sign at fixed counts](trine/README.md). In that experiment every setting starts from the same opening, and the choice is written by paid contacts.

## Choosing the question

Start U and V with one unit each, facing each other. Give U label mask 3 or 7 for bit x=0 or 1. Give V mask 5 or 7 for bit y=0 or 1. These masks and the absence of earlier pages are supplied opening choices. The rest of the system is empty. The two stations make no payment on their own.

Choose the question after preparing the bits, before the first payment. Give two extra units to U for x or to V for y. Then use [ordinary alternating service](../../../../../../../../../../SPEC.md#opening-and-service) until settlement. The experimenter sets no further permissions, dates or messages.

| Preparation | U | V | Reader of x | Reader of y |
|---|---:|---:|---:|---:|
| Level 4 | 0 | 7 | 1025 | 2 |
| Both Level 202 collars | 33358336 | 32670721 | 33363969 | 32670726 |

For x, U can now pay twice in its first visit. U pays V and then the reader of x. Both payments carry U's starting mask. The reader sees 3 or 7. Before V can pay, its own labels have joined U’s and the result is 7 in every case. V pays U, which now sends 7 through its third door. For y the roles reverse. Every receipt identifies its incoming contact. Matching sender, door and ordinal recovers the corresponding issue.

## Two controls

* **Split the two units equally.** U is in the first lane and pays V. V sends the joined mask 7 back to U and out to its reader. U now sends 7 to its own reader. The two readers each receive a payment, and all four preparations give the same exterior records.
* **Keep the split but point both stations one door farther around.** Each pays its exterior reader before learning anything from its partner. Together those readers distinguish all four preparations. This control changes the apparatus.

## Why even later exterior tests cannot retrieve the missing bit

Hold the opening doors fixed and allow new funding or service choices based only on exterior information. Before either source pays, nothing in an exterior book depends on x or y. The first source issue goes to the other source. One lane finishes all its deliveries before the other can issue. No operation can turn an unpaid door by itself.

Suppose U issues first. Until then, incoming labels may have enlarged either mask. They cannot depend on the source bits. Both masks start with at least two labels, so growing a mask cannot create a new two-label page at either station. The copies of incoming pages therefore carry no extra information about either bit. If the accumulated incoming labels at U and V were a and b, V now holds the union of 7, a and b, independently of y. The incoming entry at V records U’s payload. V’s private opening remains different, but [ordinary service](../../../../../../../../../../service.c) never consults that old entry to choose an outgoing payment. Future exterior records are independent of y. The same argument applies with U and V exchanged. Thus any adaptive exterior test depends on at most one bit on each run. This assumes no additional channel that consults a source’s private records or changes an unpaid door.

## What this tests about quantum measurements

Consider four source pools. Fix one bit and weight the other equally. Measuring the fixed bit is certain. Asking the other question gives equal probabilities. This reproduces the two-basis qubit table on those four pools. Equal weights are experimental inputs. A classical memory holding two independent bits gives exactly the same answers with these access restrictions.

There is a stronger check if the four individual openings are also admitted as preparations. The balanced mixtures of 00 with 11 and of 01 with 10 have identical marginals. The proof above makes them indistinguishable to every exterior test. Suppose their quantum representations preserve random mixing and assign the same density matrix to indistinguishable preparations. Perfectly reading x forces the two x values into orthogonal supports, since the corresponding effect has eigenvalues one and zero there. Reading y does the same. Every two different openings therefore have orthogonal supports. The two mixtures would have orthogonal supports too, contradicting their equality. A model retaining extra hidden distinctions can drop the equality condition. The two sharp tables alone do not establish quantum phase.

## Replay

Run `python3 -IBS read.py` to check the [48 native trials](records.json.gz), including both endpoint words, marks, page copies and opening labels. The [reader](read.py) also checks every possible incoming five-bit union before the first crossing. With native dependencies, run `python3 -IB acquire.py` to repeat the [acquisition](acquire.py) and compare byte for byte.
