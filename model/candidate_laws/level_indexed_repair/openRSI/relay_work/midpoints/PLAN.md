# Can the same tickets date a field response at every station?

**2a and 2b · level-indexed repair v0.1 · complete Levels 0 and 1.** The final law remains open. This test extends the [comparison with separate clocks](../CYCLE.md) and the [first delivery reversals](../../../experiments/collective_current/phase_transport/radiated_phase/crest_clocks/third/on_ticket/outside/arms/REVERSALS.md). Use one mounting and its reverse on each sphere. Compare all the working contacts together.

## Before acquisition

Use placement 1 and seed 31000. Orient the undirected working contacts by depth first search from 0, visiting neighbours in increasing order. Direct tree edges away from 0 and other edges toward ancestors. Check that the directed graph is strongly connected. Stop the test on that sphere if it fails.

At each station put the inward contacts before the outward contacts in **both** its issues and its receipts. Choose the first allowed rotation of doors 0, 1, 2 starting the search at 0. Where possible put a working contact last. Read the working contacts in that same order at intake. Reverse all arrows and repeat the construction for the second mounting.

Ask for K full triples from every worker on its first K opportunities. Choose K as one plus the largest half distance rounded up from any of the five opening writers to any worker. Use ordinary graph distances from the working contacts. At a station of working degree g supply

* 4 + (K − 1)(3 − g) units on the even lane,
* 1 + K(3 − g) on the odd lane.

No further grants. Use the ordinary five independent bits, a calibration with all bits muted, and each single omission with the other four present. Run to settlement in both independent traversal orders and check against the scalar service.

## Forecast and ways to fail

1. On the muted books learn the first directed exchanges, retaining sender, receiver and local ranks. Match by directed ordinal. Number the pairs at each station by their repetitions on a single contact. Predict the same K pairs independently on each other working contact, with the same local order in every repetition. Require agreement at both ends.
2. On the marked books predict the first incoming copy of each other writer's bit. At distance d it comes in pair number ceil(d/2) through **all and only** neighbours at distance d − 1 from the writer. Predict its exact first receipt number using intake order and degree. The earlier book at the receiver must be identical under omission and the predicted entry must differ by precisely that bit. The two mountings may differ in local rank. Pair number and the set of delivering contacts must agree.
3. For each mounting remove one opening unit at the lowest numbered degree two even station. Predict the same first K − 1 pairs everywhere, followed by the loss of that station's third issue and its matching receipt in pair K. Match the first K − 1 pairs before looking for the difference. Inspect the first changed intake before any later catch up.
4. Test the timing implication on signed records. On a working contact compare the mean of the local issue and receipt dates at each end. Half the difference of the two directed travel times is the difference of these means. Around an oriented circuit all local changes have one sign. Reversing the mounting reverses the sign. If the total asymmetry keeps its sign including zero, every such change must vanish. Exact reciprocity would suffice on a single mounting. With stable directional differences over repetitions all stations should agree on elapsed midpoint intervals. Exhibit competing dates for the same readings. Neither the scheduler nor the book order supplies physical durations.
