# When did Ada learn that Bea had received her page?

On the complete Level 4 screen, Ada had the original about sources 0 and 1 by her 80th incoming payment in **both** preparations. What changed was whether she had already heard **Bea acknowledge that same original**. A reader using only local payment records recovers the answer without access to the simulator’s page, offer or acknowledgement tables.

| Observer reading | Ordinary receiving priority | Reversed receiving priority |
|---|---:|---:|
| Home that wrote the original, and its credit | 224/1 at 56 | 144/0 at 54 |
| Bea first holds that original | 78 | 76 |
| Ada first holds that original | 76 | 78 |
| Bea receives Ada’s direct offer | 79 | 81 |
| Bea sends the confirming payment, on Bea’s credit | 81 | 81 |
| **Ada receives the confirmation, on Ada’s credit** | **79** | **81** |
| Can Ada use that confirmation by her credit 80? | **Yes** | **No** |

Each column uses the same tracked pair, the same five-bit mask **19** on the final packet, the same 27th payment on Ada’s side 1 for the offer, and the same 27th payment on Bea’s side 2 for the return. A receiver’s priority changes when it records a specific contact. The first ordinary direct payments from Ada and Bea reach their peer at its credit 1. The corresponding first payments arrive at credit 3 under the reversed priority. Bea’s credit 81 and Ada’s credit 79 refer to distinct clocks. [Complete readings at cuts 78 through 82](readings.json)

**Which records changed first?** Ada’s first arrival came from Bea (3/1) in the ordinary run and from 512/1 in the reversed run. Bea’s came from Ada (0/0) and from 2/0 respectively. The first different source mask at equal local credit is at **40** for both observers. The ordinary/reversed masks there were 2/0 for Ada and 0/2 for Bea. Comparing equal direct contact ordinals, the first differing *pair-original content* arrives at Ada on Bea’s side 2, ordinal 26, and at Bea on Ada’s side 1, ordinal 27. In each case the five-bit masks agree. This identifies the change an observer reading the full packet can see.

## What can Ada learn on her own?

The supplied v0.1 apparatus carries labelled originals and echoes Ada’s most recent direct offer. Ada can compare the echoed writer and writer credit against her own retained page when the payment arrives. She can read the credit of that arrival herself. The compact raw journal retains only the physical door and source mask for each debit and credit. To reconstruct the omitted full payloads from that compact encoding, the independent reader pools the relevant local predecessors across the experiment. Ada receives no automatic copy of those remote notebooks.

A control changes **only** the priority at writer 224/1. Both Ada’s and Bea’s compact local notebooks remain byte-for-byte identical through the captured cut and Ada still receives the acknowledgement at 79. The original in the acknowledged offer now reads **144/0 at credit 52**. Consequently even knowing both endpoint door-and-mask histories is insufficient to identify this original across these preparations. Delivery of the provenance, or access to sufficient intermediate records and the copying rule, supplies the distinction. Of all 6,277 home prefixes in this cut, only the writer’s changes. The control stores that one changed prefix as a 106-byte compressed delta against the ordinary capture. [Control data](writer.json.gz) · [Memory and receipt rule](../../../RULE.md)

## How the reconstruction was checked

1. Stop the official run once Ada reaches credit 82, while the sphere is still active. Decode local arrival slots into physical doors in the acquisition step. Export each necessary home’s opening label, its contacts, and its sequence of local words. A word carries the five source bits plus a send/receive door. Omit scheduler times and receiving priorities. Start from Ada’s cut and retain local predecessors and the matching sender debit of every incoming payment. The occurrence number on a directed contact matches its two ends. [Acquisition](capture.py) · [Ordinary inputs](ordinary.json.gz) · [Reversed inputs](reversed.json.gz)
2. For each requested cut, start the independent decoder afresh. Read Ada’s next word. If a credit refers to a packet whose debit has not yet been read, request just enough of the issuing home’s prefix to reach that debit, following its dependencies in turn. Stop remote reading immediately on issuance. At 80 this consumes 355,531 local words from 6,053 homes in the ordinary case and 359,370 from 6,040 homes in the reversed case. The test deletes every later word and unused home, then gives this smaller input to a fresh decoder. It reproduces the same answer with the later events withheld.
3. On debits freeze the sender’s current labels and earliest matching original. On credits first test for a new local two-label seal, then retain a missing first copy. Bea remembers the exact page on each incoming direct offer. Her next direct return reports that stored offer. Ada tests equality with her own page on each direct receipt. The two direct observers never share a clock.
4. The same exported prerequisite records can be consumed by any ordering respecting the predecessor relation. A home’s next state depends on its own preceding state and the frozen packet identified by the corresponding directed ordinal. The offer lives at Bea and is read at Bea’s outgoing debit. The confirmation lives at Ada and is read at Ada’s incoming credit. Induction on this directed acyclic graph gives the same values in every compatible ordering. The decoder checks first-ready and last-ready work lists against the demand-driven result, including both readers’ ordered incoming rows. Reversing independent work in the original compiled executor also reproduces the captured prefixes.

This extends the earlier single-home priority experiment to a pooled, observation-only recovery of the Level 4 returned originals at finite causal cuts. It uses the declared journal and offer semantics and makes no estimate of elapsed seconds. [Previous priority study](../README.md) · [Independent reader](read.py)

To verify the readout from this directory, run:

```sh
python3 -B read.py --verify
```

To regenerate the inputs with the published simulator, NumPy and a C compiler, run:

```sh
python3 -B capture.py --verify
python3 -B capture.py --reverse-work --verify
```
