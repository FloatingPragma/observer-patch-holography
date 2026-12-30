# Can the middle observer tell whether the two releases exchanged?

**Yes.** At both signed Level 202 junctions, C first hears A and pays D in two different trials. Six transfers later the two releases have exchanged places in one trial and returned to their own places in the other. C can tell which occurred by counting how often its next payout went to a different arm from its most recent payer. Odd means exchange. The same criterion works for every collision-free schedule on this four-site guide. [Bilateral tickets](tickets.json) · [Independent reader](read.py)

### 1, 2a and 2b · The readings at C

Use the [two measured junctions](../README.md), C = 33358336 for a signed work saving of +⅓ and C = 32674305 for −⅓. One spendable unit starts at each of A and T, and the spare arm D is empty of spendable units. In both rows below C pays D, A and T in that order. The laboratory permits one payer at a time. C reads the alternating receipts and issues in its own book. All other participants supply matching tickets to check the actual trajectories.

| Incoming arms at C | C’s three passages | Transfers to a different arm | Where the original releases finish |
| --- | --- | ---: | --- |
| A, T, D | A→D, T→A, D→T | 3 | T, A |
| A, D, T | A→D, D→A, T→T | 2 | A, T |

Both rows begin with the same two entries at C and pay each directed branch once. The second row therefore challenges the earlier first-receipt identification. We reproduced both rows with both receiving priorities on physical collars three and six. Removing the service permissions and simply releasing both grants gives two receipts at C before it pays either one. In that control there is no unique assignment of its two available units to its payouts. [Native acquisition](acquire.py)

### Why the bit suffices, and where it fails

When C is empty between passages, its three leaves carry the two moving units and one vacancy. Every passage that changes arms swaps a unit with the vacancy. A return to the same arm leaves that ordering intact. At a cut that restores the two occupied leaves, the vacancy is back where it started. The parity of those swaps therefore gives the permutation of the two releases. On each measured chart the reader checks all 81 starting door orientations and every next authorized collision-free payment on the star until an exit or collision. It finds 28 closed occurrences giving eight distinct words. One word exchanges the pair.

Now give the T arm a second station and park one spendable unit there. Route the other A→T→D→A through C. C records three changes of arm, yet the moving release returns to A and the parked one never pays. Both units occupy the T branch at different sites during part of the trial. These fresh tickets check the limit of the three-leaf count. The longer-arm control tests the ordering of work trajectories. The earlier signed work calibration covers the four original sites.

For arbitrary lengths, order the three branches A, T, D and order the sites within a branch from C outwards. C knows the starting branch occupancies and updates them through its own receipts and issues. During a passage from branch i to branch j the other unit stays in some branch k. The passing unit is nearest to C when it leaves i and when it joins j. Consequently it precedes the other unit before the passage exactly when i ≤ k, and afterwards exactly when j ≤ k. Toggle one bit when those answers differ. Other movements preserve the order. If the same two sites are occupied again, that bit reads exchange parity. The [finite check](guide.py) verifies this formula on 27 guides with arm lengths one through three, including two releases on the same arm.

This argument requires two moving surpluses on simple branches, a known opening, and movements into vacant positions. A bypass, an unrecorded crossing of two releases on an edge, or two arrivals together at C requires a separate analysis. The three-branch rule gives the direct verdict on the longer-arm control.

**OW-07 remains Conditional.** C measures a difference of trajectories. Both a positive and a negative quantum exchange phase fit these tickets. If an effective quantum description represents C’s two parity values by orthogonal records outside the analyzer, tracing over just that bit makes the analyzer’s probabilities the same for either phase. This is a [finite implication](../../../../../exchanged_pair/RecordPhase.lean) under that record hypothesis. The next interferometric test must establish coherent preparation and specify how the analyzer treats C’s parity record. A longer collision-free arm alone preserves C’s ability to distinguish the paths.

Run `python3 -IBS read.py` and `python3 -IBS guide.py` for the two standard-library checks. Run `python3 -IB acquire.py` to reproduce the archive with the native repair. [Replay both comparisons in the Collider](https://ldc.floatingpragma.ai/?view=openwave&experiment=exchange-at-one-junction)
