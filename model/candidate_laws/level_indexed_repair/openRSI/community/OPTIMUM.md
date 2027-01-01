# Which agreement selects the 96-ticket frequencies?

**2a and 2b · [Single-release comparison](ENTROPY.md) · [Exact replay](receiver.py) · [A3](../../../../../docs/BASIS.md#a3--maximum-randomness)**

At their second receipts, the three V readers can jointly identify the preparation. Yet even fixing **every individual book distribution**, the joint J,R record, the original sign distribution and the split distribution leaves a higher-entropy choice. One additional comparison between J and the second V selects the reference census under a uniform prior on its distinct histories.

## Which histories enter?

Work on the same three placements, straight gates and full grants as in [R's test](RECEIVER.md). Each V receives its partner sign and original sign in that order. Call a branch unsplit if these agree. In each branch the second sign gives one bit of the original orientation and disagreement gives one bit of the split. The three readers together can thus distinguish all 64 straight instructions. The replay checks the reconstruction before using the enrollment. Each distinct instruction gives one distinguishable joint history here.

Use the **32** instructions supported by the two L+ and one Z+ preparation. The split code is one of 1, 2, 5, 6, 7. An unsplit first branch A requires $z=+1$. These are restrictions of this preparation. They are supplied, along with a uniform reference on distinct supported histories. Counting each repeated ticket as a separate alternative would already encode the weights.

Take a finite cover including the joint comparison of all three V records. Use the induced reference on each smaller record. In the comparison fixing individual book distributions and the J,R distribution, the corresponding smaller relative entropies are constant. With positive weight on the separating joint record, minimizing the weighted sum then reduces to maximizing joint Shannon entropy. Additional varying patches can change the problem.

## An alternative with all those records fixed

Use the split as the row and the initial sign code as the column. The gate stays straight. Change just these four multiplicities.

| Split | Sign code 1 | Sign code 5 |
|---|---:|---:|
| 5 | 4 → 3 | 1 → 2 |
| 7 | 4 → 5 | 4 → 3 |

The replay checks each individual word, page and registered peer-report distribution and the joint J,R record before and after. Both margins stay fixed. The entropy strictly increases because $3^6\,2^2\,5^5<4^{12}$. Its initial slope along this edit is $(\ln 4)/96$ in nats. For a positive alternative joint prior $\pi$ to make the original weights stationary along this direction would require $\pi_{510}\pi_{750}/(\pi_{550}\pi_{710})=4$. This is a test of that prior when no further constraint binds this direction.

## One comparison closes this finite optimum

Measure $X=P(\text{A unsplit})$ at the first V's second receipt. This is already fixed by its book. J multiplies three signs on its third receipt. Match that answer with the second V's report on receipt two and measure $Y=P(z=+1,\ \text{B unsplit})$. Matching across observers is supplied. The four-count edit increases $Y$ by $1/96$.

| Disjoint class | Distinct histories | Reference mass | Count of each history |
|---|---:|---:|---:|
| A unsplit | 8 | $X=24/96$ | 3 |
| Positive $z$ and B unsplit | 8 | $Y=8/96$ | 1 |
| Remaining | 16 | $1-X-Y=64/96$ | 4 |

For the joint entropy alone the two frequencies suffice. Strict concavity makes the optimizer $P_*$ uniform within each class, giving exactly the indicated weights. It also satisfies all the fixed smaller distributions, so remains the unique optimizer with those constraints imposed. For any $P$ with these class masses,

$$
H(P_*)-H(P)=D(P\Vert P_*).
$$

Indeed $\log P_*$ is constant within each class. Thus all feasible first derivatives of this **joint** entropy vanish. The R and V edits of the [source test](ENTROPY.md) preserve both frequencies but change one later score apiece. The complete joint entropy has zero slope along each, although the smaller record entropies have nonzero slopes. This distinction also holds when one uses natural logarithms throughout.

## A forecast from the two frequencies

Set $h=X+Y$. At the optimum, within each of the first two classes the $(z,m)$ counts per orientation are $(1,1,0,0)$, and in the remaining class they are $(0,1,2,1)$, in the order $(++,+-,-+,--)$, from the 32 supported instructions. The orientation is uniform within each class. Hence

$$
P_*(z,m)=\left(\frac h2,\frac{1+h}4,\frac{1-h}2,\frac{1-h}4\right),
\quad P_*(z=m)=\frac{1+h}4,
\quad P_*(a=b=-1,\ z=m)=\frac{1+h}{16}.
$$

At $h=1/3$ this predicts **32 equal pairs at the third V and 8 positive indicators at R per 96**, without using their observed frequencies to calculate the forecast. Both agree on all placements. This is an inference checked on an existing census. The two edits show why knowing $X,Y$ alone cannot predict either reading without the optimum. A3 on this finite cover remains conditional on the support, reference and constraints. The law has yet to select these inputs for unprepared histories.

## What if the smaller records can vary?

The choice of cover matters even for exactly the same prior and two frequencies. Keep only the support and $X,Y$ fixed. Include the joint record of the three V readers, all individual books from the replay and the pooled J,R patch. Give each patch its induced prior from uniform mass on the 32 histories. The [R edit](ENTROPY.md#vary-the-two-readings-independently) preserves $X,Y$ and changes no other single-reader distribution. Its joint entropy derivative vanishes as above.

On J,R the reference-to-prior ratios depend only on $(z,m)$ by orientation symmetry. The edit preserves this pair distribution, so that relative entropy derivative also vanishes. On R alone the same ratios are one outside the two-minus branch. Inside, in the product order above, they are $(2/3,8/9,4/3,4/3)$. The edit moves one count from the second cell to the first there. Hence

$$
D_R'=\frac{1}{96}\ln\frac{2/3}{8/9}=\frac{\ln(3/4)}{96}<0.
$$

**Any positive weight on R excludes this candidate optimum for this cover.** The measurements needed to tell the two models apart are the late page and E report on R's own clock. A rule for which records are constrained and which are independently weighted is a physical input to resolve.

## Can a different independent prior repair the discrepancy?

Keep that last cover, the two measured frequencies and the same 32 allowed histories. For the **prior**, allow positive mass on all 64 straight instructions. Let it choose uniform original triples independently of the splits. Allow any joint distribution of the first two splits, but make the third split independent of them. Denote the prior probability of agreement on C by $p$. Use its projections as the references on the smaller patches. No $0<p<1$ works.

1. The R edit preserves the original and split distributions. Thus the expected log prior on the full history is constant. Its entropy has zero slope, so its relative entropy also has zero slope. The J,R derivative is again zero because the $(z,m)$ distribution stays fixed. Only R contributes. Outside two minuses its observed and prior probabilities agree. On two minuses it moves one count from disagreement to agreement at fixed positive $z$. Its relative entropy derivative is
   $$
   \frac{1}{96}\ln\frac{1-p}{2p}.
   $$
   Both edit directions are feasible, so any positive weight on R forces $p=1/3$.
2. For this $p$, the prior agrees with the enrollment on the entire original triple and third split. For each original triple the counts are 4 agreeing and 8 disagreeing. This fixes the J,R distribution. The replay checks over **all 64** instructions that each individual book changed by the V edit is a function of that triple and third split. All these patches start at their prior distributions and have zero relative entropy derivative. Every other individual distribution remains fixed under the edit.
3. The V edit takes four counts from split 1 to split 5, preserving the first two splits and the original triples. Each move changes the prior probability by a factor of two because only C changes. The full entropy has zero derivative. Hence the full relative entropy has derivative $-4\ln 2/96$. Its strictly positive weight makes the weighted derivative negative, contradicting optimality.

This excludes independence of C under the other stated hypotheses. It leaves correlated priors, constraints that prevent one of the edits, and covers with other varying comparisons to test. A calibration that counts a record twice must justify both weights.
