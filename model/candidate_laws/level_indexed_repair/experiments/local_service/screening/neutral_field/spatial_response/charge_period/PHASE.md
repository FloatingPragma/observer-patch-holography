# One witness recovers the missing number of source grants

Five preparations used the same hidden source at station 28 and the same settled opening. The later probe directions resolved the dose modulo **2,160**. Observer 7 counted receipts from station 2 during the source window. Giving her single count to the later observers resolved the **exact integer dose difference** for every pair. The count and the probe reports use different parts of the history. The decoder was derived after registration. [Probe windows](probes.json.gz) · [Observer 7’s five counts](witness.json) · [Decoder](phase.py)

| Grants at 28, revealed afterward | Later probes, relative to blank (mod 2,160) | Receipts from 2 at observer 7 during source window | Combined reading relative to blank |
| ---: | ---: | ---: | ---: |
| 0 | 0 | 0 | 0 |
| 1 | 1 | 0 | 1 |
| 2,159 | 2,159 | 497 | 2,159 |
| 2,160 | 0 | 497 | 2,160 |
| 2,161 | 1 | 497 | 2,161 |

All ten **signed differences** can be decoded without designating a blank or consulting the source log. A known blank only fixes the origin of the table. The after-clearance readings alone give the same answer for zero grants and 2,160. The 497 receipts alone cannot distinguish the three largest doses. For unrestricted doses at this donor, zero extra counters are insufficient and one suffices. The forecast for 497 extra receipts on the period pairs preceded the trials. The exact reconstruction on the intervening doses is a further consequence.

## Why one count suffices at every dose

Determine weights from the earlier 38-station contact survey. With collector weight zero, solve \(Lw=e_2\), where \(L\) is the grounded three-door Laplacian and \(e_2\) is one at station 2 only. It gives \(w_{28}=497/2160\). At each station assign a rational offset to each ready side. Starting at zero for side 0, the change in offset when \(u\) pays \(v\) is

$$w_u-w_v-\mathbf1_{u=2,\ v=7}.$$

The three changes at each station sum to zero by the measured contact equation. The local cycle therefore closes as an ordinary real-valued account. During a payment, the two stock changes contribute \(w_v-w_u\). If 2 paid 7, add one to the witness count \(C\). The sum of weighted stocks, offsets and \(C\) is conserved at every ordinary payment. An external grant at 28 increases it by \(497/2160\). Stocks agree at both clearances. Thus for **any** doses on two copies of this opening,

$$\Delta(\text{pooled offset})+\Delta C=(497/2160)\,\Delta(\text{dose}).$$

Each station reports only the first paid side it exercised in the later probe train, which reveals its ready door at clearance. The offsets can be pooled from those reports. Dropping \(C\) leaves the same equation modulo one. Since 497 and 2,160 are coprime, it still gives the dose difference modulo 2,160. Restoring the one observed integer lifts that result to the unrestricted dose difference. On several active sources the right side is the sum of their weighted grants. The one-source identification is essential for interpreting it as a dose at 28. [Cyclic-door theorem](../TURNS.md) · [Registered period comparison and cuts on observer 7’s clock](README.md)

**Implication for OW-01.** This proves a sharp integer reading for all doses of the specified source and identifies precisely which observer record makes it available. It also locates a limit on a putative electric measurement. An additive real charge read solely from later directional equivalence must vanish on this finite source group. A charge recorded through the prior history can evade the obstruction, as the witness exhibits. An electric interpretation still requires independently isolatable products to carry the same calibrated charge as the physical parent. Neither a stored phase nor an inferred count at the donor establishes that premise.

Run `python3 -B phase.py --blind-only` to score using just the late probes, or add `--with-witness` to recover the integer differences. Omit `--blind-only` to verify each answer and the extracted witness counts against the withheld bilateral records. The decoder uses SymPy to solve the independent contact calibration exactly.

A subsequent four-arm test directly checked the restriction to a known donor. One grant at 24 and one at 28 gave the same pooled real reading, 497/2160, with observer 7 at credit 94 in both cases. The independently calibrated parity was even at 24 and odd at 28. These two instruments can therefore be distinguished on actual source records. [Matched reading and parity control](equal_response/README.md)

## Which witnesses does a proposed real-valued charge require?

The same argument gives an exact test for any proposed linear reading of the source history on this roster. Let \(q_u\) be the real charge assigned to a grant at station \(u\), with the collector grounded. Suppose the laboratory retains the late directional probes and one selected source-window door count for every payer in a set \(S\). It can reconstruct \(q^T\Delta g\) for **all** grant pairs precisely when \((Lq)_u=0\) at every omitted payer.

For sufficiency, set \(b=Lq\). When station \(u\) pays neighbour \(v\), advance its offset by \(q_u-q_v\), subtracting \(b_u\) on the single counted door of that payer. These offsets close at every station. The observed offset difference plus \(\sum_{u\in S} b_u\Delta C_u\) gives the desired reading by conservation. For necessity, take any omitted payer \(u\). Compare two nonnegative grant patterns whose difference is \(Le_u\), using its positive and negative parts. The [whole-turn theorem](../TURNS.md) gives identical late directions and identical counts at all enrolled payers. Their proposed readings nevertheless differ by \(q^TLe_u=(Lq)_u\). Thus an omitted nonzero coefficient has a specific indistinguishable control. The one-witness meter above realizes \(Lq=e_2\).

This criterion applies to unrestricted source programs, with one extra counter per enrolled payer and only the directional reports thereafter. An independently supplied total can lower the number of counters. A recipe that proposes weights for electric charge can now name the smallest set of source-window records needed by this instrument, before testing whether isolated products in fact carry that charge. [All-source reconstruction and a held missing-witness control](../source_counts/README.md)
