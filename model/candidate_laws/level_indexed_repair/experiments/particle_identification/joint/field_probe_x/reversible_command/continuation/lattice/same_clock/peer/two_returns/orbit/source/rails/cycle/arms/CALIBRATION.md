# The same counts can require different predictions

**2a · [Four arms](README.md).** Suppose an observer compares only the four final signs at one sampled origin, reported in the order A,C,B,D. The frequency of each string is its count over the eight origins. The operator may request zero to four turns. The time of the sample, other origins, private records and intermediate pulses are outside this restricted comparison. The experiment itself retains those records.

Use eight openings. All have four extra units per branch. Choose the split giving each offset in the [phase calculation](COUNTS.md#what-a-pulse-can-change). These offsets are supplied. The [tapes](poles.json.gz) test both door orientations at Level 2 and on the bounded Level 202 patch.

| Opening | Offsets A,C,B,D modulo eight | Initial four signs, equally frequent |
|---|---|---|
| X+ | 0,0,2,6 | 0001, 0010, 1101, 1110 |
| Y− | 0,6,2,0 | X+ shifted left one place in each string |
| X− | 0,4,2,2 | X+ shifted twice |
| Y+ | 0,2,2,4 | X+ shifted three times |
| Z++ or Z+− | 0,2,0,2 or 0,6,0,6 | 0000, 0101, 1010, 1111 |
| Z−+ or Z−− | 0,2,4,6 or 0,6,4,2 | 0011, 0110, 1001, 1100 |

## Which operation?

With the **fixed pulse** on C and D, the X and Y distributions shift left once each time. Each Z pair has the same starting distribution, yet one pulse distinguishes all four Z openings. For Z with labels $(z,p)$ the first label tells whether A agrees with B and the second whether A agrees with C **after one pulse**, with + for agreement. C and D now have the opposite agreement to A and B. Two pulses bring back the initial distribution, and three reverse $p$ in the one-pulse answer. The [check](check.py) reads these outcomes from all four branches.

With **feedback at H**, use H's earlier four-exchange counts. If C and D agree four times in eight, use the forward pulse. If they always agree or always disagree, use the hold pulse. H decides before receiving the next grants. This preserves the Z distributions and turns the X and Y distributions. The [native test](probe.py) checks all 32 resulting releases against the full fixed-control records. H has access to more than one sampled origin.

The **jointly calibrated operation** in [local.py](local.py) goes further. For all eight openings it gives the left shift individually at each matched origin. Both buyers infer the required controls from their respective records, including the dates conveyed with payments. Its final distribution agrees with H's feedback. The experiments need different controls and make different predictions for intermediate readers.

## Exact sizes of the restricted descriptions

Assume one positive trace-one matrix per preparation, affine mixing, equal matrices for mixtures that agree on every allowed report, and a common positive measurement for each requested operation count. This last condition allows different measurements at different counts. The stronger test asks for **one repeated channel followed by one fixed measurement**, with all information carried between calls inside the description.

| Four signs reported together | Separate measurement for each count | One repeated channel |
|---|---:|---:|
| Fixed pulse | 8 | 12 |
| H's feedback or the jointly calibrated operation | 6 | 6 |

**Lower bounds.** Initial parity separates the odd X,Y space from the even Z space perfectly. Perfect discrimination requires orthogonal supports because an effect with probabilities one and zero acts as identity and zero there. On X and Y the two balanced mixtures agree at every count. Their common support is spanned by either opposite pair. At zero turns A=C identifies the X sign with certainty on X±, while C=B identifies the Y sign on Y±. On the common support both effects are therefore projections. They come from a single four-sign measurement, so they commute. Indeed each joint effect is bounded above by each of its two marginal projections, hence supported in their intersection. All four intersections occur with probability 1/4 in the balanced mixture. This needs at least four dimensions. Retaining only one of these questions would change the argument.

The fixed pulse distinguishes all four Z openings with one measurement, requiring another four dimensions. With feedback only the two Z signs remain distinguishable in this comparison. For a single repeated fixed-pulse channel, consider the four Z outputs after **one** pulse. The detector already distinguishes these four. They have odd parity, hence are orthogonal to the initial Z space. One more pulse makes them even, while every initial X or Y input would remain odd after one pulse. The same channel must therefore separate their supports from the initial X,Y space too. This adds four dimensions.

**Attainment.** Four classical labels suffice on the odd sector, one for each pair of agreement signs $a$ for A=C and $b$ for C=B. Each label gives two complementary odd strings with equal weight. A left shift sends $(a,b)$ to $(b,-a)$, taking agreement as $+1$. Encode each X or Y preparation by fixing the corresponding sign and splitting the other equally. These weights are measured jointly. The feedback cases need just two additional fixed Z labels. For fixed pulses with separate measurements, four Z labels and the measured count-dependent answers suffice. With a repeated channel, take eight Z labels and permute them by
$$
E(z,p)\longrightarrow O(z,p)\longrightarrow E(z,-p).
$$
At E emit the initial Z distribution for $z$. At O emit the two complementary odd strings with A=B agreement $z$ and A=C agreement $p$. Give both equal weight. Each model is diagonal. Its initial weights respect every observed mixture identity. For fixed pulses initial parity separates the sectors, the X,Y contributions are determined by the zero-turn report, and subtracting them at one turn determines the four Z weights.

These are predictive dimensions on the stated menu. The [earlier one-reader qubit](../CALIBRATION.md) uses fewer comparisons. The full clock histories can reveal more. Neither the cosine nor a need for extra dimensions establishes a noncommuting physical phase.
