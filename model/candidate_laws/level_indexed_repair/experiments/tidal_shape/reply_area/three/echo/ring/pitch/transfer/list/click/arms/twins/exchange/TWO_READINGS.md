# One observer's whole journal stays fixed as the other's answer switches

**2a · Level-indexed repair v0.1, bounded Level 202, seed 1486.** Observers 40 and 19 read two reports on the same run. When two measured currents have magnitude one, changing their relative sign switches 19's answer. At 40 even the complete journal stays fixed for each choice of the two purchase dates. The conclusion holds for **any common weighting** of those dates.

We can also prepare either signed current alone. With specified equal weights the two binary readings separately fit the two familiar measurement bases of a two-mode quantum system. The observers can pool the answers. A single isolated qubit cannot give that joint table. The distinction between measuring a phase and assuming a quantum system matters here.

[Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=two-readings) · [288 settings](two_readings.json.gz) · [Acquisition and checks](two_readings.py) · [Two currents](CURRENT_GATE.md) · [Clock ratios](TIES.md)

## Two real counters

Use the [paired preparation](PAIRED_PROBE.md) and keep the same registration between 19 and 40 throughout. Here are the unshifted instructions.

* Observer 40 answers $P=1$ if its receipt 41 reports **38** receipts at 19. Otherwise it answers zero.
* Observer 19 subtracts 40 from the count of 40 reported on its receipt 42. Call this $Z$.

Give 8 one extra unit at receipt 113 or 114 and 23 one at receipt 118. At 10 hold the initial route fixed and switch between the two six-unit instructions. As before, the switch uses the known route. The resulting gap at 10 is one or three. In the pooled record, independently of either sponsor's answer, count the [two signed currents](CURRENT_GATE.md) $A,B$ entering the change of circulation between 23's sponsor counts 77 and 78. One uses links incident to 38 and the other uses the remaining ring links.

| Purchase at 8 | Gap at 10 | $A,B$ | Report at 40 | Report at 19 | $P,Z$ |
|---|---:|---|---:|---:|---|
| 113 | 1 | $1,-1$ | 39 | 41 | 0, 1 |
| 114 | 1 | $1,-1$ | 38 | 41 | 1, 1 |
| 113 | 3 | $1,1$ | 39 | 40 | 0, 0 |
| 114 | 3 | $1,1$ | 38 | 40 | 1, 0 |

If the probability of buying at 114 is $p$, the probability of $P=1$ is $p$ at **either phase**. For example, at $p=1/2$ the first answer stays fair while the second changes from certain to impossible. This also holds conditional on earlier information common to the paired preparations. Additional information about the chosen date can change the odds. The settings and any distribution over them are laboratory inputs. No probability sampler enters repair.

These currents are signed counts in disjoint sets of links. Their squared magnitudes agree across the two phases. Their **gross traffic differs**. The rule for combining their records was selected on earlier data. No assertion that the experiment prepared two isolated particle paths follows from the names $A,B$.

## Can the same detectors read either current by itself?

Keep both reporting rules. Use the following pairs of thresholds at 8 and 23. Each cell gives **two** experimental settings with equal weight. For a single current vary the six-unit instruction to give gap one or three. For both currents keep the gap fixed and vary the threshold at 8. The preparation menu was chosen using a pilot calculation in the [fitted chart](FIT.md). The forecast for these counts preceded the acquisition.

| Measured $A,B$ | First pair | Repeat with different thresholds | Fraction $P=1$ | Fraction $Z=1$ |
|---|---|---|---:|---:|
| $1,0$ | (115,118), both gaps | (116,119), both gaps | 1 | ½ |
| $0,1$ | (117,117), both gaps | (118,116), both gaps | 0 | ½ |
| $1,1$ | (113 or 114,118), gap three | (113 or 114,119), gap three | ½ | 0 |
| $1,-1$ | (113 or 114,118), gap one | (113 or 114,119), gap one | ½ | 1 |

Here *one current* means the other **net** contribution vanishes. Its links can still carry payments. For these chosen thresholds the two fractions equal

$$
\Pr(P=1)=\frac{A^2}{A^2+B^2},\qquad
\Pr(Z=1)=\frac{(A-B)^2}{2(A^2+B^2)}.
$$

These are the separate predictions of the first-component and difference projectors on the normalized real vector $(A,B)$. The 128 balanced pairs agree exactly, using both routes, both receipt priorities, two sets of thresholds and four shifts. They repeat the four-row table 32 times on related settings. Equal weights are essential to the fractions.

**Three checks on scope.**

* On the lower current alone, 40 sees 37 or 39, both scored zero. The raw count distinguishes the two gaps. The two-mode formulas concern the named binary readings. They do not reproduce every accessible detail of a single-current trial.
* At [(113,117)](THRESHOLDS.md) the same native protocol gives $(A,B)=(1,0)$ yet both answers are zero on all 32 settings. On 32 further controls use the [blank](PAIRED_PROBE.md) at (114,117). It has $A,B=1,0$ and $Z=0$ for **both** gaps. The inferred vector alone cannot predict a reading across changes of the preparation and probe protocol.
* Stop copies on 19's receipts 41, 42 and 43. Its remaining spending limits are 401, 396 and 391, independent of either measured sign. The difference between reports supplies no independent energy calibration.

## What can describe both answers on one run?

At the stated weights, order the four joint outcomes by $(P,Z)$. Each row of the second table is uniform on one edge of this square. We ask for a fixed quantum measurement with four effects. The input may vary by preparation. No other register tells the apparatus which preparation was selected.

**Three dimensions suffice.** In four coordinate directions indexed by the outcomes, take the subspace whose coordinates sum to zero. For a row supported on outcomes $i,j$, prepare $(e_i-e_j)/\sqrt 2$. Project the four coordinate effects onto the subspace. They sum to its identity and return exactly the observed probabilities.

**Two dimensions cannot suffice.** Each effect vanishes on two distinct preparations. Those preparations have different output distributions, so their supports together span at least two dimensions. A positive effect that vanishes on both is zero in dimension two. All four effects have positive readings somewhere.

**One bit with a shared coin.** Allow the preparation and detector to share a fair coin independent of the chosen row. On heads choose between 00 and 11. On tails choose between 01 and 10. Each allowed edge contains one corner of each pair. Send the bit selecting its corner. This reproduces the balanced table. The isolated dimension bound excludes such a shared register.

For a classical bit this explanation also has a test. Fix all random choices independent of the row. The decoder can return at most two corners. To hit all four edges these must be opposite corners. Their parity is the same. Thus with zero errors the probability of odd parity must agree across the four rows. Even with errors the largest parity difference is bounded by the sum of the four probabilities of landing outside the designated edge. Indeed the deterministic assignments missing any edge have at most that total weight. A 2 to 1 bias on one edge moves its parity probability by $1/6$. No single classical bit with preparation-independent shared randomness then suffices for the exact table.

**Change one weight.** Keep the same records but give one member of the first pair twice the weight of its partner. Keep all other pairs balanced. Even three dimensions now fail. In dimension three the same nulls force each nonzero effect to have rank one. The two unused effects on any preparation have different supports, since otherwise their columns of probabilities would be proportional. This forces each preparation to have rank one as well. The matrix of inner products between the four preparation vectors and four effect vectors must then have rank at most three. Its squared absolute entries are the four observed distributions.

Only two terms can be nonzero in its determinant. To cancel they must have equal magnitude. Their squared magnitudes on the balanced table are both $1/16$. On reweighting they are $1/24$ and $1/12$. Four classical outcomes, or a four-dimensional diagonal representation, still suffice. The different minimum concerns how much information the chosen preparation table and fixed detector require. It says nothing about a change in a particle's physical dimension.

## Reproduce

Use shifts $s=0,4,10,17$. Add $6s$ to both relay thresholds and $4s$ to sponsor cut indices at the relays. Add $2s$ to the sponsors' receipt numbers and report counts, and subtract $10s$ from each spending limit. The [earlier square](CURRENT_GATE.md) at 8 is still four on gap one and zero on gap three. All contact words, grant locations, report streams and spending limits also agree with the unchanged [propagation chart](PREDICTION.md). This tests the signal timings used by the microscopic observers. No macroscopic gravity reading is inferred here.

Run `python3 -IBS two_readings.py` here. With simulator dependencies use `python3 -IB two_readings.py --native` to rebuild both traversals and the digests of the expanded journals.
