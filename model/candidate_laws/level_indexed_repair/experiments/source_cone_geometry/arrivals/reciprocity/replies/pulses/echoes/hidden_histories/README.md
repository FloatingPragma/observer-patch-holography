# Can 539 detect a difference absent from every exterior book?

**Yes, with one change to the preparation.** Two openings of level-indexed repair v0.1 give identical payment books at every working register except four. Moving one unit from 0 to 542 before release lets 539 distinguish the openings at its first dispatch. In every case 539 finishes with exactly 43,217 receipts. This is a test of access to an ordinary record. The final law remains open.

## 1 · Two openings

This follow-up uses the [outside apparatus](../OUTSIDE.md) on a complete Level 3 sphere with seed 61081, placement one and 51,000 units. Start from its first encoding of zero with the same five funded relays. Replace the right-hand settings in order 275, 514, 516, 524, 537, 541, 542 by

| Opening | 275 | 514 | 516 | 524 | 537 | 541 | 542 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| A | 0 | 0 | 0 | 0 | 1 | 1 | 2 |
| B | 0 | 0 | 2 | 0 | 2 | 0 | 0 |

The pair was chosen by looking for different internal payments with identical outgoing contacts in a short calculation on the funded branch. Compare the unmodified supply with a second preparation that reallocates one initial unit from 0 to 542 in both openings. No intervention is made during service. The added unit at 542 is the smallest positive integer change there. The selection and both preparations are supplied.

## 2a · Which payment can each observer read?

At its first receipt, 541 hears from 530 alone. Its next issue goes to 542 in A and 516 in B. This is a retained distinction on 541's own book. In the ordinary supply run the complete ordered payment words, including packet labels, agree at all 2,546 working registers outside 516, 537, 541 and 542. Their final retained pages agree as well.

Observer 539 reads the payers **before its first issue**. Every entry in this table is a local receipt. The two priority choices change the order when both pay.

| Supply | A | B, ordinary priority | B, reversed priority |
| --- | --- | --- | --- |
| Ordinary | 522 | 522 | 522 |
| One unit moved | 522 | 522 then 542 | 542 then 522 |

This follows directly from [the payment rule](../../../../../../../../SPEC.md). The three potential payers are 522, 532 and 542. Before the first issue at 539, station 522 is funded for all three doors and 532 has only its resident unit. With ordinary supply 542 also keeps its only unit. With the extra unit it uses its first available door, leading to 537 in A and 539 in B. Thus the first dispatch at 539 occurs at local credit one in A and two in B. In reversed priority the first receipt alone separates them. In ordinary priority both first receipts come from 522.

## 2b · What the comparison establishes

Among the 2,546 exterior registers, only 275, 524 and 539 change payment words between A and B with the extra funding. The endpoints 527 and 539 finish with identical counts across A and B for either supply. Even at 539 an observer who keeps only the total misses the distinction.

In a mixture with weight p on B, the chance of seeing 542 before the first issue under the changed preparation is exactly p. The same two definite histories, read by a classical detector, explain the entire contrast. An interference test would need to change that chance while controlling the preparations and the path information available to the detector. Matching all the unprobed exterior books alone leaves that information unconstrained. No free clock, quantum phase or elapsed proper time follows from this comparison.

Run `python -IB compare.py` and `python -IB compare.py --reverse-work` with the project environment, NumPy and a C compiler. The [reader](compare.py) checks the eight full native fingerprints and compares the words directly on both traversal orders. No half-service index enters a clock reading.

## Which second measurement would work?

This pair lets us decide a stronger question. Suppose one seeks a quantum description on the two distinguishable opening alternatives. Let E be the effect for 539 receiving from 542 before issuing. For each fixed supply use the same detector across alternatives. Its two measured basis probabilities are (0,0) or (0,1). In **every** positive quantum reconstruction on that span the corresponding operator is respectively zero or the projector onto B. This remains true for arbitrary support dimensions if the probabilities are certain on the supports. For a positive contraction, probability zero implies E annihilates the input support, and unity implies I−E annihilates it. Hence neither detector can read a relative phase, even if a coherent preparation is granted. Changing supply chooses a different experiment.

Here is a quantitative test for a replacement analyser. On a two-dimensional path space write u and v for its independently calibrated click probabilities on A and B. Positivity of E and I−E bounds the squared magnitude of the cross term by min(uv,(1−u)(1−v)). For preparations with the same populations (1−p,p), the entire possible probability range therefore has width at most

    4 √[p(1−p) min(uv,(1−u)(1−v))].

The bound is sharp. Choose a real off-diagonal element equal to the square root of the minimum and opposite relative signs of pure inputs. At p=1/2 and u=v=1/2 the allowed width is one. A useful analyser must have room for contrast **on both basis paths**. A passing control with a supplied coherent operation tests sensitivity only. In particular, adding random reporting to a sharp payment would still give a diagonal effect. These are finite statements about the specified alternatives, with no assumption of coherent hardware on the reference law.
