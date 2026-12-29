# How much work did each source supply? [OW-08]

**Four observers can infer their own external funding from the work they can spend at the two ends of an experiment and the payments recorded in between.** In the three original releases, 1679 and 1689 each received one external science grant. In three replacements that gave the late listener exactly the same record, 1285 and 1666 each received one instead. The inference uses no external grant log, source labels, or count of work remaining elsewhere. [Original and substitute records](../substitute/README.md) · [Paired assays](books.json.gz)

## How each observer prices its opening and closing inventory

Start from the scientific opening or ending on a matched copy. A neighbouring pilot makes a funded turn, giving the observer one opening receipt. While other stations hold their payments, give the observer two opportunities to pay. The pilot makes another funded turn. The observer counts its issues between its two pilot receipts. The reader checks the paying and receiving ends, both marker turns, and the absence of other incoming work in the interval. The measurement program supplies both service opportunities, and an unfunded attempt can refuse.

With stock $s$ immediately before the first marker, its payment brings the stock to $s+1$. Ordinary service retains one resident. The count is therefore $\min(s,2)$. Starting with zero, one, two and three units at 1666 gave **0, 1, 2 and 2**. One paid issue resolves exactly one resident. Two issues leave the stock above a lower bound. At each of the four sites every measured science endpoint gave one issue, and a second copy given one extra grant gave two. There were 96 measured endpoint windows across the six releases and four additional calibration windows on each of two physical collars. The probes alter the holdings and doors on their copies. The science interval uses its original unprobed books. [Native acquisition](acquire.py) · [Independent bilateral check](read.py)

| Science preparation | 1679 issues / receipts | 1689 | 1285 | 1666 | External grants in the same site order |
|---|---:|---:|---:|---:|---|
| Each original launch schedule | 7 / 6 | 9 / 8 | 7 / 7 | 7 / 7 | **1, 1, 0, 0** |
| Each of the three local replacements | 1 / 1 | 7 / 7 | 8 / 7 | 8 / 7 | **0, 0, 1, 1** |

If $s_0,s_1$ are the initial and final stocks, and $D,R$ the issues and receipts, local conservation gives $G=s_1-s_0+D-R$. Both stocks measure one throughout this table. In the primed replacement the opening assay follows the three priming payments and the science interval excludes those payments. The late reporting payment also falls outside the interval. Stocks are nonnegative, incoming local grants add work, and every scientific debit and receipt is recorded. These properties of ordinary service connect the measured task to the inferred grant count. The arithmetic implications have a [finite Lean proof](SourceWork.lean).

There is also an earlier lower bound. With one starting resident and one required after an issue, the cumulative issues minus receipts in any prefix cannot exceed the grants admitted by then. In each original, the very first entry at 1679 and at 1689 is a payment on credit zero. In a replacement, 1285 first **receives**. Its third science entry already requires at least one external unit there. A first receipt alone cannot settle the source question.

Together the four comparisons establish the amount supplied at each named site, including zero, on these preparations. They do not assign an individual disposal after a meeting of two surpluses. The [two-rail test](../../assignments/README.md) determines which such assignments the books admit. To convert this work budget into a physical radiation or missing-energy measurement, the observers still need a common energy calibration and independent identification of the in- and outgoing excitations.

Run `python3 -IBS read.py` to infer the grants from the deposited records and `python3 -IB acquire.py` with the simulator dependencies to repeat the measurements.

The same work comparison has now been made at six timed arrivals of grant 36 on the gravity team’s bounded 1503/11 preparation. The emitter and receiver can test the work and source history on the same ticket that dates the crossing. [Clock, work and prompt return](clock_bridge/README.md)
