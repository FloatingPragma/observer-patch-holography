# Two rates that last through all twelve messages

**A preparation of fifteen marks keeps a two-to-one difference in angular response through the whole book.** Two readers can agree on the response and get opposite signs for an entropy change. The difference comes from whether they retain the intermediate direction. This tests a proposed identification with a source for gravity.

[Janus Interval](README.md) is an experimental relative of Janus, the reference law. The final law is open. [Predictions](STATIONARY_PLAN.md) · [Reader](stationary.py) · [Counts and digests](stationary.json) · [Tests](test_stationary.py)

## 1 · What lets a rate difference persist?

Work over the binary field. For a launch $x$ and no later intervention the [product rule](DERIVATION.md#what-selects-the-duration) gives

$$
z_{-1}=z_0=x,\qquad z_{j+1}=z_{j-1}+Lz_j,\qquad d_j=Lz_j .
$$

Here $L$ adds the home and its three neighbours. Each bit of $d_j$ selects the short response at the next question. The indices compare positions in the authors' books. The first two profiles agree exactly when $L^2x=0$, since $d_1=d_0+L^2x$. This already suffices for agreement at every later position. The profiles obey the same recurrence and $Ld_0=0$. Induction gives $d_j=d_0$ throughout. The product columns cycle through $x,x+d_0,x+d_0,x$. This conclusion concerns the recurrence through settlement.

Which profiles can occur? They form $\operatorname{im}L\cap\ker L$. As $L$ is symmetric, its image is the orthogonal complement of its kernel. On these two charts every pair of kernel basis elements, including repetitions, has zero binary inner product. Thus every kernel element occurs. Its lifts are any one solution plus the kernel. A profile that is invisible as an added launch can be sustained as a difference of rates by a *different* launch.

| Homes | Kernel dimension | Fixed profiles | Largest common contact radius |
| ---: | ---: | ---: | ---: |
| 20 | 6 | 64 | 1 |
| 80 | 12 | 4,096 | 3 |

The last column asks for two centres, one surrounded entirely by short responses and the other entirely by long responses, out to the same contact radius. The test checks every profile and every centre. It finds a pair at the stated radius and none one step farther. At every home the number of neighbours of unlike rate has to be even. In particular an isolated change of rate cannot persist. These are restrictions on the contact graph. They give no physical radius.

On 80 homes mark the first twenty addresses except multiples of four, numbering from zero. The short set is 0 through 19 together with 20, 22, 24, 25, 32, 34, 40, 41, 48 and 50. It contains the radius-three neighbourhood of 16. The long set contains the radius-five neighbourhood of 78. None of the 4,096 launches for this specific profile has fewer than fifteen marks.

## 2b · Compare events before comparing rates

Home 20 sends both 1 and 28 the same twelve words. Use the signed direction just before each receipt as the endpoint. Between successive receipts the intervening word at 1 always implements $H$, while 28 always implements $F=H^2$. Both implement $F$ after an empty launch. Every comparison held on all sixteen matched pairs of settled spheres. Each pair shares one seed from 14810000 through 14810015.

The angular response assigned on the first interval thus predicts the conversion on the other ten, in contrast to the [single release](README.md#2b--which-events-can-be-compared). The settings predict the same conversion. This compares receipts by common emission. Transfer times and independent proper clocks are still open.

## 2a · Does the source inferred from entropy have a definite sign?

Hold fixed the authors, their word positions and the empty reference. Let the experimenter substitute the marked launch with probability $\epsilon$. Use the [finite entropy comparison](../janus/MODULAR.md) on two specified angular records. Both include the signed direction at launch. One keeps the last direction of each subsequent word. The other also keeps the intermediate direction after the first page. The second and third pages always end in the same direction. For each author its first neighbour in gateway order reads the endpoints and its last neighbour reads both turns. Each report arrives directly. Count a given report only once in each record.

Let $P$ and $Q$ be the empty and marked distributions of one such record under ideal draws. Every possible marked angular sequence has positive empty probability. The launch directions have the same distribution. The derivative in nats is

$$
\left.\frac{d}{d\epsilon}S((1-\epsilon)P+\epsilon Q)\right|_{0^+}
=(\mathbb E_Q-\mathbb E_P)[-\log P].
$$

The reference probability factors into an opening and successive conditional transition probabilities. This makes the score additive even for consecutive words. The opening cancels in expectation. For the complete sign journals the support condition fails already at launch. Applying the same finite formula there would be invalid.

**Endpoints.** From a given direction $p$ use the [transition tables](DERIVATION.md) for individual output directions $r$. The change per short word is

$$
D_e=\sum_r (H_{pr}-F_{pr})(-\log F_{pr})=-0.04465205\ldots
$$

Indeed $H$ assigns greater probability than $F$ only to $p$, the most probable outcome under $F$. The table distinguishes individual directions. The counts in the receipt group directions of equal probability for scoring.

**Both turns.** Let $a=(1+1/\sqrt5)/2$ and $h=-a\log a-(1-a)\log(1-a)$. In the empty reference each of the two steps is straight with probability $1/16$. Its score then equals $\log16$. Given an oblique step, the mean score is $\log(16/3)+h$, since its five acute and five obtuse directions have individual reference probabilities $3a/16$ and $3(1-a)/16$. A short word has $2/6+5/16$ straight steps on average, a long one $2/16$. Therefore

$$
D_p=\frac{25}{48}(\log3-h)=+0.26515510\ldots
$$

This sign persists if one changes which of the two questions is straight when exactly one is straight. More generally the [unique counts](DERIVATION.md#1--two-choices-suffice) force the same derivative for any mixture of zero, one and two uniform oblique moves with the same short kernel and unchanged empty reference. The mixture weights must be independent of the angular outcomes.

**What the receivers read.** Changes are marked minus empty mean scores per word. Each of the 30 changed authors contributes eleven words per run, giving 5,280 words per preparation. The other 50 contribute 8,800. Both groups were fixed by the plan. No first-sign product enters either score.

| Authors | Reader | Empty | Marked | Predicted change | Measured change |
| --- | --- | ---: | ---: | ---: | ---: |
| 30 | Endpoints | 2.47767 | 2.43295 | −0.04465 | −0.04471 ± 0.02066 |
| 30 | Both turns | 4.57796 | 4.85302 | +0.26516 | +0.27506 ± 0.08998 |
| 50 | Endpoints | 2.48012 | 2.48012 | 0 | 0 ± 0.01600 |
| 50 | Both turns | 4.58133 | 4.58133 | 0 | 0 ± 0.06970 |

The [planned bounds](STATIONARY_PLAN.md) cover all eight means simultaneously at 95% under independent ideal draws. At fixed launch, the conditional score distribution is the same at every starting direction of the same response type. Count whole words. Use the log ratio of the largest and smallest positive reference probabilities per step, doubled for two steps. The table adds the two radii without assuming independent arms. Equal outside scores follow from the common draws.

**Limit for gravity.** On this preparation the two derivatives cannot both be positive multiples of one common nonzero source. The omitted conditional entropy contributes exactly $D_p-D_e$ by the chain rule. If the reader independently retains the intermediate directions with probability $u$ for the whole experiment and records its choice, the derivative is $(1-u)D_e+uD_p$. Its sign switches near $u=0.144$ while the law and the endpoint clocks stay fixed. Identifying a physical entropy requires specifying the observable algebra and accounting for what is discarded. This experiment supplies neither a fixed-volume survey nor a stress calibration or a nontrivial modular flow.
