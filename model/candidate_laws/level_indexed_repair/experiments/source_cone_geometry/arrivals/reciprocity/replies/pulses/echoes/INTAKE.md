# Can the two phases keep time through the same three receipts?

**The measured increments disagree with equal time per receipt.** Even allowing different positive durations for the three slots fails if both phases count their own calibrated incoming weights. Each phase measures a different input to the apparatus. On a whole turn the mix of inputs repeats, which hides the difference.

This result tests a clock interpretation of [level-indexed repair v0.1](../../../../../../../README.md). The final law remains open. The [plan](INTAKE_PLAN.md) specifies how to extend a [complete report](CUT.md) to intermediate events. The extension is a choice. The three receipts give us their local order. To infer their durations we test what would follow if each extended report measured a uniformly running phase at the root.

## 1 · Opening and 2a · Intermediate readings

Use the [same four complete Level 3 settlements and archived books](CUT.md#1--what-is-available). No new opening enters this comparison. On each arm take two successive appointments at 527 one call apart for which both trees on that arm are complete. At the second appointment 520 or 524 has just issued to 527. Read that root's preceding intake in the order recorded. It contains the two children and 527.

Begin at the earlier cut. When a child pays the root, advance that child's entire subtree to the matched second report. Remove any older payment from the root to this child counted in transit. Include one unit at the root for each receipt through that entry. The intake from 527 adds one such unit without advancing either child. Finish by including the root's issues. They leave the fractional charge unchanged after accounting for transfers to children.

The [reader](intake.py) computes the charge at each step from doors and transfers. In a separate calculation it counts the external inputs in the matched subtrees directly from their books. For the two probes use the first site next to collection and the root respectively. The table gives the **incoming weight** in each slot. Divide each entry by the denominator in its row. Elapsed phase advances by the negative of that weight modulo one turn.

| Root | Probe | Denominator | First child | 527 | Other child |
| --- | --- | ---: | ---: | ---: | ---: |
| 520 | 273 | 144 | 55 | 21 | 13 |
| 520 | 520 | 144 | 21 | 63 | 39 |
| 524, active branches | 275 | 107 | 41 | 16 | 9 |
| 524, active branches | 524 | 107 | 16 | 48 | 27 |

Under ordinary priority the order is as displayed. The other children are 609 and 537. Opposite priority reverses the order. The straight control at 524 reproduces the numbers for 520.

At **each priority** the comparison succeeds on 212 consecutive pairs at 520 and 148 at 524 with active branches. There are 27 common pairs, the first ending at 293. The straight control has 212 and 178 respectively, with no common pair. These are counts of eligible pairs among the first 990 calls. All eligible pairs match the table. The overlapping pairs need not be statistically independent.

### Why the increments run backwards

For a probe let \(f=x_1\) be its observed rate per appointment, with \(x\) the [harmonic weights](BRANCHES.md#why-these-particular-rates-follow-from-the-repair). Write \(e=1\) for the first probe and zero for the root probe. The collector does not pay. The first child's only other exterior contact pays once, adding \(f\). The root receives \(x_2=3f-e\) from 527. Every working exterior contact contributes once in the full comparison, of total weight \(1-f\). The other subtree therefore adds \(1-5f+e\). Subtracting these contributions modulo one gives the three predicted advances

\[
                 -f,\qquad -3f,\qquad 5f \pmod 1.
\]

Their sum is \(f\). The minus signs describe phase representatives. They say nothing about time running backwards. The calculation requires both matched cuts, the specified supply and a full intake at the root. The intermediate records are comparisons of several books. They do not give 527 direct access to an internal phase.

## 2b · Three tests of a shared clock

**Equal durations.** A constant frequency through three equal intervals would give three equal advances, at any choice of whole turns. They differ. Even fitting the best constant increment, the maximum circular error is at least \(7/48\) of a turn on the left and \(16/107\) on the active right, for either probe. Sort the three phases on the circle. Half the complement of the largest gap is the minimum covering radius. These are errors in the increments.

**Let the durations vary and use the calibrated weights.** Give the chosen exit a unit payout and every other exit zero. Require a sum of site values per spendable unit, with a periodic correction depending on the local ready door, to balance every single payment. At site \(u\) the correction across an issue must change by \(x_u-y\), where \(y\) is the destination or payout value. Summing over the three doors forces the harmonic equation. Its unique solution fixes the weights in this class. Thus the incoming amounts define a specific real advance before reduction modulo one. The unit payout, per-payment balance and class of counters are hypotheses.

Write \(a=x_1\) for the first probe and \(b=3a-1\) for the root probe. The two columns for the first child and 527 in the table are \((a,b)\) and \((b,3b)\). Their determinant is \(b>0\). Two scalar clocks at fixed rates measuring the same two durations would have proportional columns. This rules out that interpretation even at a single root, without matching the two arms. For example, at 520 the first slot takes \(55/89\) of the turn by one incoming counter and \(21/123\) by the other.

The ambiguity has a concrete source. Three times the first row of either arm minus its second row is exactly \((1,0,0)\) after division. Counting one extra turn on the first input would make the second reading three times the first everywhere. All fractional observations would agree. Doing so changes what the counter pays for. Also, subtracting the measured incoming weights from the fractional charge change leaves zero. There is no independently advancing phase in this residual.

**Release the winding choice.** Drop the input calibration and allow any constant frequencies agreeing at integer appointments. At 520 the two signed frequencies \((-89,-267)/144\) give the observed advances over the three positive fractions \((55,21,13)/89\). This is an exact alternative based on just one input counter. The two phases alone cannot establish two independently ticking instruments.

### How fast must a clock assigning the same slot fractions to both roots run?

This is a stronger hypothesis for the 27 common pairs. Normalize each local turn to one and require the same three positive fractions on both arms by payer role. Agreement on matched payments alone does not impose this. The **least possible maximum absolute frequency** across the four probes is \(56694/107\), over 529 turns per appointment. If every frequency must be positive the minimum is \(64965/107\), over 607. No such rates were measured. These are exact alternatives and bounds for the chosen correspondence. An independent physical speed limit would be needed to exclude the alternatives.

To check the bounds, let \(L=15408\) and let \(n_i=L f_i\) for the four rates in table order. Lift them to frequencies \(m_i/L\), with \(m_i=n_i\bmod L\) in the sense of congruence. Put \(g=\gcd_i |m_i|\). Then \(g\) and \(L\) are coprime since the reduced denominators have least common multiple \(L\).

For each \(c\) in \((-1,-3,5)\) the corresponding slot fraction \(t_c\) must satisfy \(m_i(t_c-c)\in L\mathbb Z\) for every \(i\). By Bézout's identity this is equivalent to \(g(t_c-c)\in L\mathbb Z\). Thus \(g t_c\) is a positive integer congruent to \(gc\) modulo \(L\). The three least positive residues must sum to at most \(g\). This suffices because the remainder is a multiple of \(L\) and can be assigned to any slot.

Conversely, try any coprime \(g\) satisfying that test. For each probe choose a multiple \(m_i=g k_i\) by solving \(k_i\equiv n_i g^{-1}\pmod L\). Take the smallest absolute representative, or the smallest positive one for the positive case. This gives a feasible lift even if its numerators share a larger divisor. To bound the search, \(2L+1\) always works here. Once the best maximum frequency is \(B\), improving it requires \(g\le107 B\) since \(g\) divides the nonzero integer \(107 m_3/L\) by coprimality. The [exact search](intake.py) gives these witnesses.

| Choice | Three fractions in table order | Four frequencies |
| --- | --- | --- |
| Either sign | \((5959,2469,1021)/9449\) | \(-9449(1/144,3/144,2/107,6/107)\) |
| Positive | \((9161,12075,419)/21655\) | \(21655(1/144,3/144,1/107,3/107)\) |

There is a short independent check. The first fraction requires \(g>L/2\) since \(g(t_{-1}+1)\) is a positive multiple of \(L\). On each arm three times the first frequency minus the second is an integer divisible by \(g\). Below 608 turns in absolute value its magnitude is less than \(4\cdot608<L/2\). Hence it vanishes. It suffices to enumerate two lifted first frequencies of magnitude below \(608/3\), then check the first two positive slot lengths leave room for the third. The [tests](../../../../../../../test_local_returns.py) perform this enumeration and check both witnesses directly.

### Consequence for calibration

A further successful date at a complete turn would leave all these alternatives in place. To test a free clock, use a comparison that survives a change in relative input timing and whose calibration does not use either of the two measured currents. Test a prediction at an identified intermediate event. Keep the report delay separate from any measured phase. The rejection here concerns the proposed intermediate cuts and specific rate hypotheses. It leaves other clocks, event correspondences and physical interpretations of a complete turn open.

The [classification of additive balances](MEMORY.md) separates the nine invariant messages from the repeatable advance due to the incoming payments.

Run `python -IBS intake.py` for the intermediate comparisons and both frequency searches.
