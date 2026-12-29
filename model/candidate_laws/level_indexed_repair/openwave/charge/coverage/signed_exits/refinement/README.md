# Does the unit measured at source 0 survive one refinement?

**2a, 2b · A held source gives a noninteger reading.** Source 0 admits 25,703 grants on the complete Level 1 sphere. The six working payers at collector home 79 record 167 more odd-lane than even-lane exits. From the same cleared opening, source 11 admits the same dose. The payers record an excess of 305 odd-lane exits. Their measured ratio is **305/167**. Both endpoint corrections vanish on these two trials. Of the 158 working point preparations, **20 have integer response in this source-0 unit and 138 have denominator 167**. The exact full-turn equations predict all 158 from the paid contact chart. [Observer receipts](receipts.json.gz) · [Cold reader](read.py)

This tests the proposed signed collection meter for OW-01. The apparatus assigns the same gain to all three collecting directions and opposite gains to the two paying lanes. On Level 0 these choices gave magnitudes 1, 3 and 11 in that opening's source-0 unit. Placement 1, seed 5007, and four opening grants per working lane apply at both levels. The collector occupies home 19 on Level 0 and home 79 on Level 1 under the ordinary small-sphere convention. With the *same* sign convention, the source-0 response per grant changes from +1/27 to −167/25703. A point release at a named lane is a preparation. Its identification with an independently isolatable charged product still needs an electric comparator. [Level 0 restored batches](../../event_balance/portable_charge/README.md)

## What the payers record

Each trial starts on its own copy of the settled Level 1 opening. Each admitted dose is entered in the donor's local book. All funded service then runs freely to clearance. The columns below are counts at the outlet payers in physical home/lane order. Each pair gives the even and odd payer. Each payer dates its issues through its own book, and each donor records its incoming-credit clock at admission and clearance. The elapsed global execution time plays no part.

| Funded register(s) | Admitted | Home 76 | Home 77 | Home 78 | Even minus odd | Closing-door correction |
|---|---:|---:|---:|---:|---:|---:|
| 0 | 25,703 | 4,312 / 4,378 | 4,311 / 4,377 | 4,145 / 4,180 | −167 | 0 |
| 1 | 25,703 | 4,378 / 4,312 | 4,377 / 4,311 | 4,180 / 4,145 | +167 | 0 |
| 10 | 25,703 | 4,816 / 4,612 | 4,093 / 4,044 | 4,094 / 4,044 | +303 | +2 |
| 11 | 25,703 | 4,612 / 4,816 | 4,043 / 4,094 | 4,044 / 4,094 | −305 | 0 |
| 11, 28, 80, 82, 86 | 5, one each | 2 / 2 | 0 / 0 | 0 / 1 | −1 | +25704/25703 |

Registers 10 and 11 are the two lanes of home 5. Their predicted responses are opposites. Ignoring closing doors misses this comparison by two counts. Counting both lanes positively instead returns the admitted dose in every trial. The journals thus distinguish the signed reading, unsigned transport, and the finite-door contribution.

## Why the finite reading predicts each point response

Let $h_u$ be the signed collection per grant from register $u$ after accounting for incomplete local turns. At a collecting door use the paying lane's sign as the terminal value. One complete turn at a working payer gives

$$
3h_u=\sum_{k=0}^2 h_{v_k}.
$$

The cold books contain paid issues through **all 474 working door slots** including the six exits. Every internal edge has matching ordered payloads at both ends. A harmonic difference with zero boundary cannot have a nonzero maximum or minimum in the interior, since equality propagates along paid contacts to an exit. Lane exchange reverses the terminal signs, hence $h_{2i+1}=-h_{2i}$. On the 79 working homes the reader solves $(3I+A)e=d$ in rational arithmetic, with $e_i=h_{2i}$, working adjacency $A$, and number of collecting doors $d_i$. It checks the resulting equations separately on every working register.

Price each ready door relative to door zero by $b_u(k+1)-b_u(k)=h_u-h_{v_k}$, wrapping the index modulo three. The full-turn equation makes the price single-valued. For a cleared batch, paid internal movements cancel between endpoints. Summing the remaining terms gives the signed exits plus the sum of the closing-minus-opening door prices, equal to $\sum_u n_u h_u$ for admitted doses $n_u$. The greatest possible absolute correction is bounded by the sum of the 158 local price ranges, **300864/25703 < 12 exits**, independently of dose. A zero net correction can include many changed doors. Ninety register doors change in the source-0 trial.

## What symmetry and the choice of unit decide

- The paid chart admits a threefold cyclic permutation of the collector neighbours 76, 77 and 78. The reader explicitly extends it to all 80 homes and verifies the invariant readings. Equal gains are the only linear three-direction gain assignment invariant under that cycle, up to scale. Reversing the lanes reverses the response. These symmetries persist with the noninteger ratio at source 11. They concern the signed response per grant. Individual ticket dates need not share the symmetry.
- Every point response is an **odd** integer times $1/25703$. In source-0 units every signed integer combination lies in $(1/167)\mathbb Z$, which excludes exactly one half. Two point grants also cannot add to any one point grant in this meter, since their numerators have opposite parity to a single grant's. These statements apply to the additive reading including closing doors. Whether an isolated physical product carries that reading during separation is open.
- The *primitive lattice unit*, the smallest positive response attainable by a sum of grants, is $1/25703$ in raw signed-exit units. Every point preparation has magnitude at least $121/25703$, so no choice of another single-site standard makes every point integral. Five admitted grants at registers 86, 28, 11, 80 and 82 contribute numerators −1373, −351, −305, +431 and +1599. The reader recovers their sum of **one** from the native five-grant trial. No combination of fewer grants attains this unit on the measured chart. The register list was selected from the solved chart to test the lattice spacing. Choosing that composite as a standard requires an independent physical reason.

**Refinement limit.** A complete Level 3 placement admits a pooled linear combination equal to half its source-0 response. Two single-grant controls there produce the same raw outlet word. [Four-collector counterexample and native receipts](L3.md)

## Reproduce the comparison

From this directory run `python3 -IBS read.py` for the archived observer comparison. With the candidate's NumPy environment and C compiler, run `python -IB acquire.py` to reproduce the archive from native service. The five continuations use the ordinary scheduler and the same cold cut. The archive contains the full cold books, complete continuation books for the six collecting payers and funded registers, and all six local directional tallies for every other worker. Acquisition also matches every ordered internal payload before it compresses those other workers' books into tallies. The cold reader checks each bilateral tally, the holdings at clearance, the admissible door counts and the full preserved words. [Native acquisition](acquire.py) · [Reference law](../../../../../SPEC.md)
