# Which clock can date the two legs?

**Every common reconstruction that uses only the three flight journals and assigns positive leg durations gives a more inward change in mean radial velocity for C3 at survey dose 24.** Matching the reconstructed durations needs no extra assumption within that class. The identical inputs enforce it. The geometry measurements still distinguish the two preparations. [Measured source-minus-vacant displacements](../README.md)

### What the three stations record during the flight

On both preparations the formation makes no entry at 20, 115, 124 or 27. At launch their local credit and debit counts are all zero. The complete original flight has just two paid transfers. Here are the entire new journals in the archive’s hex encoding.

| Observer | Local entries on both preparations | Encoded words |
|---|---|---|
| 20 | Issues the marked job at receipt count 0 | `80` |
| 115 | Receives from 20 at 115[1], then issues at that count | `8380` |
| 124 | Receives from 115 at 124[1] | `84` |
| 27 | No entry | Empty |

Both ends sign each transfer. All three per-cut books also agree across preparations in their listed ready doors and clock counts at these four stations. The original job carries marker 16. Its packet does not contain a separate timestamp report from each site.

Apply any fixed deterministic timing procedure to these same receiver journals, station identities and opening clocks. If its two outputs are positive durations, both preparations must receive the same pair. At dose 24, subtracting the two reconstructed velocity changes yields a strictly negative result for **every** such procedure. Local receipt numbers alone do not define the procedure. Subtracting 115[1] from 124[1] as raw integers would give zero to the second leg.

### What a paid clock at 27 can compare

A separate radar exposure at each cut lets 27 enroll the station then holding the job. On each fresh copy 27 starts with zero credits and zero debits. With twelve grants at 27 and six for the reply, its emission-to-echo readings are **0→2, 0→5, 0→12** on both preparations, with the same signed outgoing and returning routes at each cut. The weaker six-plus-two exposure gives **0→2, 0→5, no return**. At the third cut the stronger pulse runs 27→10→101→124 and returns 124→115→20→27. Station 124 records one more receipt between accepting the pulse and issuing the reply. The deposit from the original job has already arrived. None of the three stronger echoes preserves the original source vacancy comparison. [Radar acquisition and receiver protocol](../../radar/README.md)

For an explicit reconstruction, assign each target the midpoint of 27’s two receipt counts on its corresponding copy. This convention gives 1, 2½ and 6 on each arm, hence two positive separations of 1½ and 3½ in 27’s clock units. Their ratio 7/3 also exceeds the 96-grant threshold of 0.949977, giving a more inward inferred change there for this particular reconstruction. The midpoints summarize three separately funded round trips. They did not occur on a single clock during the original flight. Other comparisons can distinguish the arms even in timing data. At the first cut, a six-plus-two exposure from **25** follows matching routes but returns on its fifth receipt under C3 and its third with C vacant.

In that last control 25 identifies the same echo, its second return from 30 along 25→30→27→20→27→30→25. Its incoming neighbours through the echo are 2, 30, 12, 2, 30 with C3 and 2, 30, 30 with C vacant. The two extra receipts come from side contacts 12 and 2. This measures a change in the caller’s own clock count with the reflector and return route held fixed. The post-echo bids also show that the experiment disturbed the pre-exposure source comparison.

### What the original clocks leave open

The journal at 115 orders its receipt before its issue. The next receipt belongs to 124. No single observer dates both successive positions, and 27’s clock has no intervening entry on the original branch. For example, a hypothetical effective dating can assign 20’s issue, 115’s receipt, 115’s issue and 124’s receipt the ordered times \((0,1,1+v/2,1+v)\) for any \(v>0\). These are possible descriptions of the recorded order. Choosing \(v=1\) on the blank and either \(1/4\) or 2 on C3 preserves the original clock records and puts their second-leg duration ratio on opposite sides of the required 0.493737 threshold. The independent radar shots do not time either leg of that unassisted flight. A calibrated common-frame duration or a carried proper clock requires another comparison.

Run `python3 -ISB read.py` to check both ends of the two original transfers, all local clock openings and the paid controls from the raw archives. [Receipt reader](read.py)
