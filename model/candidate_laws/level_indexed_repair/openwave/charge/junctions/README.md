# Can a conserved odd reading move through a junction?

**On opening 4001, source 5 sent one unit to Ada (station 0). On her receipt 102 she could pay station 11 once without help. Station 11 could then pay once.** Six binary readings computed from the paid records stayed with the payable unit on both contacts. On a second trial, 5 and 11 each sent a unit. Ada recorded both at receipts 102 and 103 and could pay two separate neighbours. The combined reading was even. The receivers could each pay once. A no-grant control let Ada pay zero times. [Local books](books.json.gz) · [Decoded examples](readings.json)

For OW-01 this establishes a finite obstruction to equal halves **during transport**. If an odd response becomes two equal responses in this assay, its entire original parity must also be recorded elsewhere. The proof keeps track of that remaining contribution at every contact. To identify electricity, observers still need an independent signed electric response of the same excitation and a calibration to the electron charge. The six binary readings do not distinguish the sign of a charge or count its magnitude. [Finite implication](Junction.lean) · [Published criterion comparison](../../MEASUREMENTS.md#ow-01--can-two-equal-responses-make-one)

### Which reading do the two junctions share?

Start from the paid contact roster of the complete Level 0 sphere. It has 38 working stations. Earlier observers measured ten independent conserved parities. A station with stock weight \(q_u\) changes its door contribution by \(q_u-q_v\) when it pays neighbour \(v\). Its ready door advances on every payment. Three advances bring it back to the same door, so the three differences must sum to zero modulo two. Ground the collector at zero. The terms can be read by comparing each station's paid directions and holdings with a matched opening. The experiment uses pooled calibration records. [Original independent calibration](../check_halves.py)

Of the 1,024 binary stock-and-door assignments satisfying these equations, six cover the largest possible number of working stations, 28. All six read one on the centres 0 and 1 and their three neighbours apiece. There are exactly **six working contacts** on which every one of the six readings passes with the unit and leaves zero change in the payer's door contribution. Each centre connects to its three leaves.

An independent calculation removes the choice to favour wide coverage. Require a binary calibration of this same stock-and-door form to pass across every one of those six contacts. Exactly 64 assignments qualify. Requiring the same unit at both centres leaves 32 with equal centre values. Exactly 16 of these read one at both centres. All 32 form the span of the six widest assignments and have five independent bits. Thus agreement of the six reported parities checks every calibration satisfying these conditions on this graph. Insisting on transfer with zero door contribution on **all** working contacts leaves only the zero assignment. The ten original parities can distinguish positions this common junction reading treats alike. [Enumeration and contact-by-contact check](check.py)

### What the observers established during a free release

We settled seeds 3000–3063 and reserved seeds 4000–4063 for the second series. Before each release, the junctions' paid opening records determine which neighbours will pay a centre first and which two receivers that centre will pay next. All eligible pairs were tested. Scientific transfers after admission run freely. To measure available work at launch, capture and exit, take a disposable copy there and ask the holder to pay its next task until it first refuses. Count successful payments confirmed by the payees. The corresponding free releases give the predicted outgoing tickets without any work challenge. Matched funding, blanks, single releases and both receiving priorities are retained. [Plan](PLAN.md) · [Native acquisition](acquire.py)

| Enrolled comparisons at one priority | First 64 openings | Held 64 openings |
| --- | ---: | ---: |
| Single launches into a centre | 179 | 132 |
| Singles leaving by a different spoke | 116 | 86 |
| Pairs entering from two distinct spokes | 85 | 57 |
| Exterior launches with the same junction arrival and task as a direct launch | 133 | 94 |

Each held pair had two payable tasks at the centre and one at each of two distinct outgoing receivers. The second priority repeats all counts and reverses the incoming order on a double arrival. No elapsed time or geometric length is inferred from a receipt count. The work meter resolves the difference between a double arrival and a blank, which the even parity by itself leaves undecided. These preparations do not identify which individual incoming unit paid which outgoing task.

### Where the identification fails

On opening 4000, start at station 18 or directly at station 11. Ada receives the same payment from 11 at receipt 99 and can pay the same next task. The grant at 18 began odd on four of the selected readings. A grant at 11 began odd on all six. The payment from 18 to 11 writes exactly the missing two-bit difference at 18. The direct and exterior trials then give Ada identical incoming and outgoing compact words at the immediate work test. This happened for **all 94 held pairs per priority**. A reading that followed the bare unit everywhere would give the wrong attribution here. Subsequent payments can reveal the difference to Ada. [Which later receipts identify the launch?](return_probe/README.md)

For two separate parts with readings \(p,p\), their combined parity is \(p+p=0\). If the incoming reading was \(b\) and all other changes sum to \(r\), conservation gives \(b=p+p+r=r\). This rules out two equal parts *with zero residual* for an odd input, on every history obeying the calibrated balance. It permits three equal odd parts. Scope matters for OW-20 as well: no sign of an electric force follows from this binary measurement. [Machine-checked balance and equal-pair theorem](Junction.lean)

Two observers later compared the funding origins consistent with their own books through paid messages. Both recorded which origin they agreed on, or received the refusal when their readings disagreed. [Seven two-way reports](return_probe/serial/report/README.md)

Run `python3 -IBS check.py` for the independent receipt and algebra audit. With the law’s NumPy and C toolchain, `python3 -IB acquire.py` reproduces both priority settings for all 128 distinct openings. From the repository's Lean directory run `lake env lean ../model/candidate_laws/level_indexed_repair/openwave/charge/junctions/Junction.lean`.
