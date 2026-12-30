# Observer 0 learns which door 7 paid

On opening 1477, observer 0 began at phase zero. Each of the two observers paid one unit. On both orders of payment, 0 recorded the same outgoing door and the same local funding entry. Observer 7, however, paid through door **0** immediately after its own grant in one order and through door **1** in the other. Afterward, 7 sent its reading to 0. On 0’s first receipt, journal entry 2, the same direct ticket from 7’s door 2, ordinal 1, carried symbol **1** or **2**. With the phase it retained before the purchase, 0 could now record the pair (phase, door). [Two-order exposures](../books.json.gz) · [Report journals](reports.json.gz)

The experiment uses a four-station aperture on Level 2, with working observers 0, 7, 33 and 65. The phase is 0’s prior issue count modulo nine. No station receives a remote flight boundary or order label. A local funding entry identifies when 7 admitted its own unit. After both flights settle, the reporting instrument gives 7 three new units and encodes door 0, 1 or 2 by the symbol 1, 2 or 4. Observer 0 uses the first new receipt from 7. All **48** live reports pass, across six phases, two orderings, two initial hand seeds and two service orders. Each funded control produces the same local issue and receipt sequences and the same ticket at the same receiving credit. A fixed-symbol reporter always sends 1, an unmarked reporter sends 0, and an unfunded reporter produces no new receipt. The extra units and code are supplied. [Native instrument and controls](acquire.py)

## How much order survives in each local book?

Each entry lists the starting phases where exchanging the order changes the indicated reading. The credit and issue words are concatenated across both flights. Adding each payer’s own grant entry to its local word gives the same sets in these comparisons.

| Reading paired with the starting phase | Seed 1477 | Seed 2026 |
|---|---|---|
| 0’s own book before the report | 4, 5 | 3 |
| 7’s first door, or 7’s concatenated book | 0, 3, 5 | 2, 3, 8 |
| Both payers’ books, or all four books | 0, 3, 4, 5 | 2, 3, 8 |

On each seed, two phases give different first doors at 7 while 0’s own records are identical. Choose the six phases uniformly and the two orders by an independent fair coin. At each phase that separates the orders, the reading gains one conditional bit. On 1477, the complete record retains **1/6 bit** beyond (phase, first door). At phase 4 both orders give door 2, and 0’s own journal resolves the order. On 2026 the selected pair retains every order distinction present in the complete record on this menu. [Earlier phase-uniform entropy comparison](../README.md)

## Which entropy changes at equal complete-history weights?

Here a complete history is the opening phase and the four concatenated local books, including their owners’ funding entries and excluding the later report. Count each **distinct history once**. If a coarse (phase, door) outcome has d compatible histories among n total, its probability at this reference is d/n. Let H be the Shannon entropy of that joint outcome and C the mean of ln d. The resulting reference satisfies H+C=ln n. For a probability shift v on complete histories with total zero, the first variations obey H′=−C′=−Σᵢvᵢ ln dᵢ. [Exact multiplicities, tangent spaces and independent reader](read.py)

* On 1477 there are ten complete histories and nine outcomes. Only (4,2) has two completions. Thus C=ln(2)/5 at equal history weights. Moving a small probability t from the unique (0,0) history to one (4,2) history, keeping the two original grants in every shot, gives H′=−ln 2 and C′=+ln 2 per unit t.
* On 2026 every one of nine outcomes has one completion. C=0 and H′=0 in every weight direction at the uniform reference. Finite displacements away from this reference can still lower H.

On 1477, two named outside counters explain why fixing even mean work closes this first-order variation. In each original two-grant exposure the indicator of the two-completion outcome equals **33’s issue count through door 2 toward 0 minus 65’s issue count through door 2 toward the collector**. Holding the mean of this difference fixes C exactly on the tested support. Holding 0’s phase marginal alone also fixes C, since the doubled outcome occurs precisely at phase 4. Consequently preserving the phase and door marginals, preserving the joint distribution of all directed issue counts, or preserving their individual means gives H′=0 at the reference. Each condition still permits variations of the history weights.

| Allowed changes of the history weights | Dimension on 1477 | Dimension on 2026 |
|---|---:|---:|
| Any change of normalized weights, same admissions on every arm | 9 | 8 |
| Preserve both phase and door marginals | 2 | 1 |
| Preserve joint distribution of directed counts | 4 | 3 |
| Preserve mean at every directed door | 4 | 3 |
| Preserve both marginals and joint count distribution | 2 | 1 |

The earlier phase-uniform experiment instead varies the order probability around one third. Its measured joint entropy slope is +ln(2)/2 with both marginals fixed. Changing the reference changes the entropy derivative. Equal weights on distinct histories here are a counting choice; dynamical selection, agreement on the physical regional entropy, matched proper volume and a calibrated area response require further evidence. [Protocol and scope](PLAN.md)

Run `python3 -ISB read.py` for the independent standard-library replay. In the simulator environment, `python3 -IB acquire.py` regenerates and compares every reporting arm and control.
