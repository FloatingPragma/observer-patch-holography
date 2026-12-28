# Why an echo cannot be counted twice

At 33364068, count every incoming ticket without the meter's tag. Start on the cleared opening with the tag at that meter alone, at most one unit at each station, one promised test grant at each of the three catchers and no outstanding tickets. Stop before any additional external funding can affect the reading. On this preparation the count is **at most the number of occupied catchers**, for any order of the three admissions and any permitted service order. The same argument holds for any number of distinct catchers under the same preparation.

A clean station has never acquired the meter's tag. Give each clean station a budget equal to its stock plus its pending test grants, less one, floored at zero. Add one for each untagged ticket in flight. Initially this total is exactly the number of occupied catchers. A vacant catcher starts with one pending grant and contributes zero. Each occupied catcher contributes one. The meter is tagged throughout.

- Admitting a promised grant replaces one pending grant with one unit of stock.
- A clean station can issue only while it holds at least two units. Issuing transfers exactly one unit of its budget to a ticket in flight. On delivery, a clean recipient gains at most one unit of budget. At a collector or a previously tagged station the ticket leaves that budget.
- A tagged payment can only keep or enlarge the set of tagged stations. All subsequent issues of any newly tagged recipient carry the tag as well. A clean ticket received by the meter removes one from the budget and adds one to the observer's count.

Thus the count plus the remaining budget never increases. Applying the bound at each ticket prefix covers different delivery orders and interrupted trials. The Lean file checks each event inequality and its composition over a finite history. The correspondence to the implementation uses the reserve of one at every payer, the recorded sender bit and permanent tag union on receipt. [Checked arithmetic and induction](CountBound.lean) · [Payment and tag update](../../../../../../service.c#L33)

For an **exact count**, every initial unit of budget must reach the meter on an untagged ticket. A unit can be lost from this reading if it reaches a station already carrying the meter's tag. The archived simultaneous challenges account for every untagged payment along the occupied leads, and in each trial the first receipt from the separate closing grant ends the meter's journal window before that funding can enter its count. The staggered challenge supplies a test where the inequality is strict. [Observer comparisons and controls](README.md)

From the repository's `Lean/` directory run `lake env lean ../model/candidate_laws/level_indexed_repair/experiments/collective_current/signed_source/two_turns/recovery/resolution/CountBound.lean`.
