# Could selection favour observers who infer three dimensions?

**Owner's hypothesis, 15 December 2026.** Observers who interpret their records in 3+1 dimensions may predict, communicate or act on those records more effectively. If successful observers or their rules tend to persist or be copied, the effective laws found in later shared records could reflect that selection.

At a [Level 3 junction](../carrier_motion/JUNCTION.md#what-can-observers-predict-with-two-numbers) a three-number affine rule predicts four held-out detection patterns. A two-number affine decoder must miss at least one probability by more than .00043 in the eight simulated trials. Three electric changes predict as well as a spatial velocity. This comparison covers predictive accuracy in a specified class. The costs and inheritance questions below remain open.

Three different things could change.

1. **Observers.** Which observers continue to write, repair their records or acquire successors that preserve their comparison procedures?
2. **Effective laws.** Which prediction rules get taught, retained or reused by the observers that can compare results? An observer could change its rule without being replaced.
3. **Underlying repair rules.** A claim that these evolve would require recorded alternatives, inheritance and differential continuation of those alternatives. The [v4 specification](../../SPEC.md) is fixed throughout this comparison.

A useful test concerns behaviour. Give each observer the same training reports, the same apparatus and the same budget. Before revealing a receiving station's next entry, require a forecast or an action such as choosing where to receive a packet. Cost the stored rule, the calibration messages, the working memory, the new traffic and the writes consumed before the decision. Test accuracy and the cost of mistakes on fresh settings. Then check which rule is actually retained at a later encounter. Counting observer copies requires an observable parent and successor relation. Counting rule copies requires a record of transmission and a test of the successor's behaviour. Repeated agreement with the same public table could arise without inheritance.

## 2a · A first task with a measurable cost

The [code](selection.py) uses the [four stations](README.md) and scores the same 32 withheld frequency sums under matched settings and 32 under a changed ratio. The estimator gets the two pilot phase pairs. The target comes from the time readings of the two other stations. The tasks, 0.1% relative tolerance and signed 16-bit fields of step 2⁻¹⁵ are illustrative choices made for this comparison. They were chosen after the unquantized survey. All numbers below are calculated on that menu. A follow-up test should freeze them before new trials.

Cost here means bits in one message after shared calibration. The two pilot readings are available to the encoder together. A real distributed implementation would also have to count the traffic that brings them together. Only the last rule requires the decoder to know which of the eight pilot settings was used. It pays three bits for that entry. Report the number within tolerance.

| Message used to predict the sum | Bits | Matched, of 32 | Changed, of 32 |
| --- | ---: | ---: | ---: |
| Sum of longitudinal and sum of transverse frequencies | 32 | 3 | 3 |
| Those sums and the signed transverse difference, fixed equal weights | 48 | 24 | 0 |
| Two transverse frequencies and the longitudinal sum, fixed equal weights | 48 | 24 | 0 |
| Three components with weights adjusted at the encoder to the measured setting | 48 | 24 | 25 |
| Both surface vectors, separate propagation | 64 | 24 | 25 |
| Both transverse frequencies and the pilot setting index | 35 | 24 | 28 |

[Full counts by scale](selection.json). The 48-bit adjusted message contains P, K, L of [Appendix M](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=109). Decoding takes one square root of three squares. The 64-bit version adds two square roots of two squares. The last version uses Eᵢ = (qᵢ + kᵢ²/qᵢ)/2 with tabled qᵢ. These operation counts do not measure local write times. The three-component message also predicts directions, which this particular score does not reward. The eight largest-scale errors reflect a finite stencil. A different tolerance can change the ranking.

## 2b · What could select a law?

**A limit on any selection argument.** The [finite recoding theorem](PairedSpace.lean) checks the deterministic step of the following argument. Suppose two rules admit a reversible translation of their retained records that preserves the attainable actions, their costs, all probabilities for the next report and the observer's criterion for continuation. Start with corresponding records. Couple each step by drawing the same outcome from the common distribution. The updated records again correspond. Induction gives the same distribution of every finite sequence of actions, costs and continuations. Any difference in the expected number of successful successors must therefore come from an identifiable difference in the observations, costs or transmission rules.

This matters here. At equal weights the last two transverse entries of a three-component description can be recoded as their half-sum and half-difference. The inverse exists before rounding. A two-surface observer can use that compression too. At fixed precision, the two 48-bit rules tied on this score even though their rounding errors differ. The comparison favours retaining relative information over erasing it. It gives no unique advantage to the name of a geometry.

**Discriminating follow-up.** Vary the ratio without disclosing the setting index. Give a later observer a randomly chosen task after it has accepted the message. Include forecasting a third arrival, choosing a detector direction and transferring the rule to another observer with different axes. Use a measured clock cost for both the encoder and the decoder. Match the preparation and the initial opportunities to send, then reverse the initial assignment of rules. Check for preferential persistence or copying of the better predictor. Repeat with the relation between accuracy and continuation removed. A difference that survives this control needs an explanation independent of predictive success.

The current [guide echoes](GUIDE.md) and phase comparisons contain no such lineage measurements. The hypothesis is a proposed explanation of how observers could come to retain a shared effective description. The [range theorem](README.md) has its own premises regardless of whether selection occurs.

