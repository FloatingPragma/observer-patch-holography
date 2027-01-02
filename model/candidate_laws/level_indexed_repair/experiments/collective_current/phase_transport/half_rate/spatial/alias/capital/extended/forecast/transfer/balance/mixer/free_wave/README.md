# Which way does the free signal go?

**2a and 2b · OW-30.** Two readings at U predict whether H will pay T on the far side of the [middle circuit](../../../../../../../../../README.md). Each positive prediction has a chain of eight matched transfers, from U to T and back. Following the same circuit in reverse never works. This tests motion *within* one circuit. It leaves open how a wave travels *between* the [three readers](../../../../../../../FIT.md).

On the bounded Level 202 opening the route is

```
U       C       X       H       T       Y       B       C       U
65180 → 65183 → 65176 → 65165 → 65166 → 65163 → 65178 → 65183 → 65180
```

Every arrow matches the issuer and recipient by direction, ordinal and payload. Each recipient pays the next neighbour in the issue burst immediately following that intake. A burst may have several payers or payees. The test follows a pattern of payments and cannot identify an individual unit through such a burst.

## Hide T's entire page

U counts intakes from 65157 and 65171 in alternation, starting at 1. Read only whether C joined the first and second. Repeat that pair if the bits differ. If equal, append their complements and repeat the four bits. Index this forecast by U's intake number. T counts receipts from 65161. For each successive pair of forecast bits, T checks for H first **between** consecutive clock receipts, then **at** the latter receipt. Start between T's first and second. For example, U's `00` predicts no, no, yes, yes. At a yes, predict the eight transfers starting with U's issue to C after the indexed intake, through the indicated H payment and back at U four intakes later. At a no, predict neither the start nor the H payment.

| Free releases, both scans | T comparisons correct | Complete forward chains | Complete backward chains from the same starts |
| --- | ---: | ---: | ---: |
| 64 [mixer](../README.md) releases | 512/512 | 256/256 | 0/256 |
| Other 192 releases | 1,536/1,536 | 768/768 | 0/768 |

Use T's first six clock receipts on bounded Level 202 and four on complete Level 5. Each scan repeats the same settings. The comparison is retrospective. The [reader](read.py) uses all 64 triples on each mounting and scan in the [free books](../../../../../../../../../independent_time/books.json.gz) and checks the 320 no-grant continuations of the mixer against those books. Run `python3 -IBS read.py` here.

## Two controls

* **Could T have known locally?** Hold the two outer launches fixed. Add only the early pair B → C → U, either to the blank middle or to its opposite launch. Across all 128 pairs, T's launch contacts, initial stock and hand, and free page up to its first clock intake are identical. H's presence at that intake changes from absent to present every time. The new payment lies on a complete forward chain starting with U's initial issue before its first intake. This separate comparison excludes a deterministic oscillator using just T's own preparation and previous page.
* **Can phase alone give direction?** No. A shift of two U marks in either direction gives the same bit for all four patterns. The matched payments separate the directions. Half the reversed walks stop after one transfer and half after three. Both routes start U → C.

## An independent check on the dates

Use the [blank calibration](../../../../../../../dates/README.md) separately at each level. It assumes tied intake dates, positive repeatable handling by payer set, positive repeatable directed flight times and fixed station offsets. On each test page remove all eight forward arrows and **every issue by T** from the timing comparisons. Use the [remaining calibrated contacts](../../../tempo/read.py), including the reverse Y → T receipt alongside T's clock. Relative to U's first mark, U reads every 2q through the last return. T's clock reads 2q, 6q, 10q and so on. Thus a coincidence at T is 4q after U's corresponding intake. A payment strictly between ticks has only a bracket here. A complete return takes 8q. These retrospective date checks use other pages and can use later receipts. The bit forecast uses neither dates nor T's page.

A bank of clocks supplied with the launch phases could still reproduce the bits. Ordinary relay dynamics explain the contact chains. The route revisits C and no length or spatial wave number has been inferred. Dispersion at an independently measured wavelength remains open.
