# Can the clock ignore receipt priority?

Level-indexed repair v0.1. The final law remains open. The [first test](TOGETHER.md) found a one-tick lead growing to two when both readers processed their pilot first. Keep that result. Now date a tick at the first issue following a receipt from the reader's pilot, regardless of whom that issue pays.

## 2a · Observer reading

Predict that the new sequence of tick positions among **issues** survives every change of receipt priority on an ordinary opening. Test the paired original and reversed [books](../../../../../../../flight_clocks/contact_clocks/books.json.gz) at all three holdings on Levels 0, 1, 2 and bounded 202. Use the same pairs and pilots as in the [first plan](LOCK.md). Compare through settlement, including after any guaranteed period ends. A missed pilot or two pilot payments between issues would need separate treatment. Check for both.

## 2b · Shared order

Predict that the two chains of ticks have the same order constraints in either priority throughout each pair of runs, using both directions of all matched payments within the three books. On the six-unit Level 202 patch expect a maximum lead of one through 485 ticks in both orders. At four units in the original comparison expect the same through all registered lengths. No prediction of a constant rate or of agreement within one tick after the guaranteed span.
