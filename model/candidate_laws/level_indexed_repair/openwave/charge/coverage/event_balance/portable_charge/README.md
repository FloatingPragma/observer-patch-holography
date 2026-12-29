# A held charge reading with three collector placements · OW-01, OW-12

**Four homes away from the source predict its measured lane difference.** Fund the two registers at home 0 separately on the complete Level 0 sphere. The earlier restored cycles gave either 1 and 1 or 1 and ½, depending on the outlet gains. Now repeat source comparisons at homes 6, 7, 9 and 12 while moving the collector according to the reference law. Five comparisons at those homes predict the original difference for *any* six fixed signed outlet gains in each placement. The three sets of gains may all differ. [Twenty-eight native source batches](receipts.json.gz) · [Independent receipt and prediction check](read.py)

### What the observers measured

The normal five-source placements 1, 79 and 82 select collector homes 19, 16 and 15. Every run starts from its own native settlement with seed 5007 and four initial units at every working register. The six outlets are the working payers that log a payment into the collector. At the enrolled source a marked batch of grants starts the clock interval. After clearance, the issued directions show that every working door has returned to its original position, and the paired debits and credits restore every worker's holding. The original home-0 standard takes 162 grants per register. The other batches use 6,480. All generations are from the unchanged repair service. The held home-0 counts also reproduce those of the earlier individually cleared grants. [Earlier source comparison](../../README.md#what-the-six-outlets-can-establish) · [Acquisition](acquire.py)

For home $i$ and collector $m$, let $d_i^{m}$ be the first register's readout per grant minus the second's. Use a common unit wherever a difference is compared. Define $A_i=d_i^{19}-d_i^{16}$ and $B_i=d_i^{19}-d_i^{15}$. The predicted reading is

$$
8d_0^{19}=4B_6-2A_7+B_7+2A_9-B_{12}.
$$

Each coefficient can be checked against the measured normalized count at each separate outlet with the other seventeen gains set to zero. This verifies the identity on all eighteen inputs before combining them. For 168,804 grants the reader audits 5,182,380 issued payments, matching the ordered payloads on every working contact. A passive collector contributes only its payer's exit record.

| Reading per grant | $B_6$ | $A_7$ | $B_7$ | $A_9$ | $B_{12}$ | Predicted $d_0^{19}$ | Held $d_0^{19}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| One unit per exit | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| Even-register exits 15/2, odd-register exits −6 | 0 | 1 | 2 | 1 | −2 | ½ | ½ |

**A falsifying measurement.** A half-unit source difference requires at least one of the five cross-placement changes to have magnitude **at least 0.4** in the same unit. The bound is sharp. The absolute coefficients sum to 10/8, and an explicit signed calibration in the reader attains changes (0.4, −0.4, 0.4, 0.4, −0.4) with a held difference of ½. Thus upper bounds strictly below 0.4 on all five would exclude a half in this detector class. With individual error bounds, weight each by the absolute coefficient in the prediction. Changes in the physical instrument between runs are covered only to the extent that its six gains are stable within each placement and all outputs are expressed in a common calibrated unit.

**Four comparisons suffice if the two alternate collectors are compared directly.** Write $D_i(m,n)=d_i^m-d_i^n$. A second receipt test gives
$$
8d_0^{19}=-8D_2(19,16)+4D_6(16,15)+D_7(16,15)-D_{12}(16,15).
$$
The four changes on the signed meter are −1, 0, 1 and 5. They predict the held ½ again, and the reader checks each of the eighteen outlet coordinates. The shorter test amplifies a common comparison error by at most 14/8. The five comparisons with one fixed reference give the tighter 10/8 bound.

Four different comparison homes are necessary for a detector-independent conclusion of this type. Even testing all pairwise placement differences available at any three of the other 19 homes admits a counter-calibration with zero differences there and $d_0^{19}=1/2$. The reader constructs one for each of the 969 triples. This lower bound applies to lane differences, this menu of homes, and independently variable signed outlet gains. [Exact controls](read.py)

### When a whole charge follows for every working register

On matched copies, each of the forty registers purchased one full three-door turn on an opening where all three payees were working. The payer's stock and ready door returned to their pre-grant values. Each of its three distinct neighbours recorded one additional credit. These forty bilateral comparisons cover the whole register graph. Moving the collector is essential because no single placement exposes every contact as a working payment. [Native full turns](receipts.json.gz)

Suppose stock at physical register $u$ has a real charge increment $h_u$ portable between these openings. Allow a separate charge contribution for each site's ready door, and an arbitrary stable gain for each collector interface. Conservation on the measured full turn requires $3h_u$ to equal the sum of the three working neighbours' increments. The forty observed triples form a connected, reciprocal graph. A maximal increment forces all three neighbours to share its value. Iterating along measured contacts forces one value everywhere. This is the [finite uniformity theorem](../../../../../experiments/particle_identification/charge/Charge.lean) applied with any working register as the comparison point. In each placement a boundary worker also visits two working payees and one collector door. Conservation of its complete turn forces the exit gain to equal that same value. Each individual payment therefore leaves the local door contribution constant. Every integer stock change has integer charge in the unit of one nonzero stock increment.

Even the weaker assumption that only the *lane difference* at a home is portable forces it to vanish. A full turn gives $3d_i=-\sum_{j\sim i}d_j$ because each side goes to the opposite register of the neighbouring home. Equivalently, assign $+d_i$ and $-d_i$ to the two registers. This is a harmonic function on the same connected measured graph and hence is constant. Its values on each pair are opposites, so they are zero. It does not follow from portability of the differences alone that all the common stock increments agree across homes.

These are finite conclusions for the stated real charge meter. The signed calibration in the table shows explicitly why cross-placement portability needs independent evidence. A physical electrical response may depend on other retained records or on correlations. Identifying an electron unit and covering every independently isolatable product remain open for OW-01. An identified bound constituent with its own measured fractional response is still needed for OW-12. On a separate transferred preparation a former collector sends an actual payment back, exposing the distinction between local source records and the subsequent guide. [Working collector comparison](../working_return/README.md)

Short pulses on the same three installations also give a portable three-valued reading. Remote standards predict opposite residues at home 0. A phase meter with an independently tested subdivision law yields a separate half-turn test. [Measured residues](ternary/README.md) · [Divided phase exposure](phase/README.md)

Run `python3 -IBS read.py` to verify the receipt archive and all counter-calibrations. Run `python -IB acquire.py` in the reference environment to regenerate it.
