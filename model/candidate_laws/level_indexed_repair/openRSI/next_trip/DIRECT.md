# Predicting the trip at both ends without a survey

**2a and 2b · Bounded Level 202, opening 1522.** Before release, 226 and 389 can each predict the same two payer lists and the index of the first matched return on [the 640 preparations](README.md#records-and-prediction). Each keeps **one local bit** from the two adjustments and reads a shared report with **eleven values**. Eleven is minimal for a common summary with the earlier local signed payment entries available. Requiring the same summary for every occurrence of a given answer raises the minimum to **twelve** with the two specified local bits.

This removes the need to give either observer the [590-class interior description](POST.md). It costs more paid contacts and requires a reporting apparatus. The code was designed on this finite catalogue. The predictions test whether the observers can actually obtain the needed information and preserve the trip. Accuracy outside this catalogue is untested.

## The two local clocks

Each observer counts receipts separately on the first funding and on the second adjustment. Use the supplied cuts at clearance.

* **226** keeps one if either count is exactly two.
* **389** keeps one if both counts are zero.

After reporting, use the same local clock as in the [original trip](README.md). Release a single unit at 226 and count new receipts from there. The comparison includes the ordered payers at each end and the first receipt number at 226 after the first visit to 389. The latter is checked on the paired trace. The observers use neither a common time zero nor a service order as a clock.

## How the report travels

Reserve the five payload bits before warming. Workers use only the signed contacts of their own two adjustments with the payloads stripped, plus the reports described below. A signed entry is one byte, 0 to 2 for an issue door or 3 to 5 for an incoming slot. An empty list is read only at a supplied clearance. The laboratory provides the local marking operation, the cuts and the [turn purchases](BOUNDS.md). Each turn restores all working stocks and next doors. No labels are erased between stages.

1. At 95 set bit 16 if both lists are empty. At 332 set it if the first is empty and the second is `04 01`. Pay **22 turns**. Each of 39 reporters reads the OR of bit 16 on its own incoming payments.
2. Apply the early section of the [local instructions](signals.json). Each row gives the worker, required Boolean value of the first report, first and second list in hexadecimal, and bit to add when all match. Pay **23 turns**. Each endpoint keeps one Boolean $e$ saying whether it received **any** low bit among 1, 2, 4 and 8 in this stage.
3. Apply the late section using the same first report and local lists. Pay **16 turns**. Each endpoint takes $q$ equal to the OR of the four low bits received across stages 2 and 3.

Every working door is paid once per turn. Hence every positive mark advances at least one link per turn until it reaches the required readers. The largest required distances in the three stages are exactly 22, 23 and 16, checked by breadth-first search. No other bit can appear by copying. Thus even a blank is decidable at a paid cutoff. The purchase uses 61 turns, or 26,230 added units, sufficient for the stated orders of service. These are upper bounds on cost. The final clearance restores the working stocks and next doors, so the [single-surplus argument](POST.md#what-it-costs-to-deliver) proves equality of the entire later signed route.

## Why eleven values suffice

Form $r=16e+q$ from the two readings. Fifteen distinct r occur. Replace 25 by 0, 24 by 12, 5 by 1 and 9 by 7. Keep the other values. This leaves eleven symbols. In [the decoder](listen.json) use the row for that symbol under `local`. The four columns correspond to 226 with bit zero, 226 with bit one, 389 with bit zero and 389 with bit one. An entry indexes `answers` starting at zero. A null in the row means an unused input. A null within an answer means no matched return.

The [reader](direct.py) checks that on each of the 640 settings both lookups give the same answer as the independent trip archive. In particular the two preparations 0/0 followed by 45 and 185, indistinguishable in [the earlier reporting experiment](POST.md#why-the-earlier-information-matters), are separated. The intermediate reading matters. Even retaining both full earlier signed lists and the final low mask alone leaves three conflicting groups at 226 and two at 389.

**Lower bound.** When both earlier signed lists at 389 are empty there are eleven different trip answers. A common symbol that supplements just the past local entries must separate those cases. This counts the distinct values a receiver must distinguish in its retained summary. It gives no lower bound on the number of physical bits in an individual payment, or on the number of turns, and it allows the report to distinguish some trials with identical answers.

## If the symbol must depend on the answer alone

Fix the same two local bits. To share a symbol, two answers must always give opposite bits at **both** readers. Otherwise one reader could not distinguish them. Thus an answer having a varying bit at either reader must stand alone. Of the seventeen answers four have a varying bit. Among the others the multiplicities for bit pairs 00, 11, 01 and 10 are respectively 2, 4, 3 and 4. Only complementary pairs can share, saving at most $\min(2,4)+\min(3,4)=5$ symbols.

For a matching construction start from r again and replace 24 by 8, 25 by 9 and 5 by 1. The `constant` rows check both local decodings and a single symbol per answer. Thus **twelve** are necessary and sufficient under this extra requirement. Raw payment histories can still distinguish trials. These are results about the specified comparisons.

## Native check

Run `python3 -IBS direct.py` for the proof on all 640 earlier records and the [native receipts](direct.json.gz). The checks include the two shortest-path cutoffs to the endpoints, the preceding delivery to the reporters, the size bounds, both decoding tables and the signed trip digests.

Run `python3 -IB stages.py` with the engine and NumPy for [native reproduction](stages.py). The selection takes the first setting in sorted order for each of the seventeen distinct answers. On every selected setting all 39 reporters received the predicted first value and both endpoints obtained the forecast. The trip matches the original signed contacts everywhere. The native examples were selected by outcome. The guarantee on the remaining settings follows from the checked earlier entries, covering distances and restoration proof. The experiment supplies a communication protocol and no absolute duration, field strength or gravitational coupling.
