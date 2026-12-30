# Measuring the modular observable with a return clock and three path readings

On a four-home Level 2 aperture, the joint record of 0 and 7 is their last pair of numbered payments. Observer 33 marks a science purchase when it makes the terminal payment at a specified outlet. It can read how many local credits pass before the same pair appears again. The signed paths in the four-home journals predict the balanced reference price of that outcome **at every marked purchase**, including after the funders change their purchase order. This establishes the observable that enters the finite entropy first law for this record algebra. [Registered experiment](PLAN.md) · [Eight continuing banks](books.json.gz)

### How a clock measures the reference price

Across a balanced 432-purchase circuit 33 registers 72 marks at each outlet and earns 108 credits. On the surveyed copy each home earns extra credits from the six-grant queries, and 33 earns 1,404 credits. Both circuits were actually repeated. For each outcome, 33 divides its mean elapsed credits between returns of that outcome by its mean elapsed credits between all marks at that outlet. This gives $1/p_*(x)$ on either mounting. Each set of full recurrence gaps adds to the same whole circuit, so the quotient follows from counting. Rescaling the ticks cannot change it. Its natural logarithm gives the reference weight $K_*(x)$ in nats. The balanced funding program selects the eight-outcome reference.

On the surveyed bank, 0 recovers the science source, numbered outlet and closing doors from its own signed entries using a restoring query on each side. For each donor and outlet, use the [oriented spanning-tree paths](../README.md). Let $J_{ij}$ be the signed crossing at spoke $j$ when reading spoke $i$ after contracting the path fixed by that donor and outlet. It is evaluated on the individual closing tree. With $U=J_{77}+J_{7,65}$, $L=J_{33,7}$ and $R=J_{33,65}$, the two record readings agree as follows.

| $(U,L,R)$ | Closing pair at 0 and 7 | Frequency per individual pair at balance | Mean recurrence in units of one mark interval |
| --- | --- | ---: | ---: |
| (0,0,0) | (0,0), (0,1) | 7/36 | 36/7 |
| (1,0,0) | (0,2) | 10/36 | 36/10 |
| (1,1,0) | (1,0), (1,1) | 3/36 | 12 |
| (1,0,1) | (2,0), (2,1), (2,2) | 2/36 | 18 |

The 216-transition census covers every recurrent opening and one-grant payer. Each outlet has 36 marked transitions. All four rows occur at both. Deleting any one of the three readings merges two different prices. One unsigned bond mask even permits 2/36 or 3/36 at the same donor. The signed readings are functions of paid journals, as are the outcome labels. Their eventwise relationship is the empirical premise. [Finite census and held reader](read.py)

### What the finite theorem now gives

For any distribution $p$ on these eight supported outcomes, write $\Delta$ for its difference from the balanced reference. The measured table identifies the modular pairing in the finite first law:
$$
\Delta H=\ln(7/10)\,\Delta\langle U\rangle+\ln(10/3)\,\Delta\langle L\rangle+\ln 5\,\Delta\langle R\rangle-D(p\Vert p_*).
$$
At fixed mean directed price the balanced journal attains the entropy ceiling. The relative entropy gives the exact shortfall, including for funding that depends on the opening. A single waiting time can differ from the mean used to infer the reference price. [Machine-checked implication](RecordedFirstLaw.lean)

Each program was run twice consecutively with and without the queries. Switching purchases three and four preserved the payer totals, the two individual routes through that exchange, the following four-door record, all seven bond probabilities at each source and both signed area tables. On outlet 1 exactly one science mark per circuit switched between two distinguishable outcomes of equal reference price. The other outlet gave its original results.

| Program on outlet 1, compared with the balanced original | Change of mean modular price (nats) | Change of inner entropy (nats) | Relative entropy (nats) | Change of mean work area |
| --- | ---: | ---: | ---: | ---: |
| Balanced, exchanged | 0 | −0.000993 | 0.000993 | 0 |
| Transferred sources | −0.009908 | −0.012269 | 0.002361 | +0.003523 |
| Transferred sources, exchanged | −0.009908 | −0.013338 | 0.003431 | +0.003523 |

The new runs retain the earlier measured volume distribution and clock-mark fraction. For these transfers the earlier area coefficient 2.812306… times the mean area change cancels the modular pairing. The order exchange produces a different finite entropy change at the same area. The strict maximum and its shortfall explain both measurements.

After collection we tested the same price table with every leaf taking a turn as the clock. Two numbered exits and either of the other leaves as the inner partner of 0 give twelve choices. Relabelling the spokes gave 6,912 correct event prices across the ordinary banks and the corresponding prices from each reference clock. This symmetry check reuses the same archive. [Transfer reader](transfer.py)

These results identify the finite regional entropy differential with three directed readings. Connecting it to the stress that a freely moving observer measures, and the work-area response to the proper area of that observer’s ball, remain separate physical premises. The relative-entropy correction concerns finite changes of this distribution. Run `python3 -IBS forecast.py`, `python3 -IBS read.py` and `python3 -IBS transfer.py` here. With the reference-law environment, `python -IB acquire.py` reproduces the archive.

One known grant per purchase, or one counted exterior outlet, suffices to recover the funder and the numbered exit even when all other science exits are hidden. The two orders separate only when a query or a signed exit resolves their intervening boundary. [Comparison with the exits hidden](EXTERIOR.md)
