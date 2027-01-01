# How much of the drive can three neighbours infer?

**2a and 2b · Two bounded Level 202 placements.** W, P and Z can infer every one-step transition of N’s pair of readings without being told the donor frequencies. They need just the histogram of successive [squared circulations](../README.md) after matching intervals. Three successive squares still leave five independent ambiguities about the order of the changes. Keeping one additional sign on the first observation resolves all five.

On each placement this predicts all **729 frequencies of three consecutive readings at N** in each of two experiments, including a change in the joint decay rate despite identical individual rates. The reader uses the same short calibration for both.

## What the observers compare

N (33358336) reads $s=(A,B)$ modulo three every 14 receipts. W (32670721), P (33363969) and Z (33358343) pool their own books. They use their signed pair $(X,Y)$ to delimit intervals as [before](../README.md#which-loops-the-observers-can-measure), then release only the specified summaries of $Q=X^2+Y^2$. This limits the information given to the predictor. The three readers themselves still have the full books.

Use uniform starting reports and let the law of successive increments $d,e$ be the same at every start. The readings are $s,s+d,s+d+e$. Both increments can have arbitrary weights and can depend on each other. Each is the measured net change for one complete command. Several choices of donors can give the same increment. The [independent](../../later.json.gz) and [paired](../../half_step/books.json.gz) tours have 2,304 and 20,736 two-command windows respectively, with equal coverage per starting report. This is a retrospective test on programmed tours. The summaries are scored before reading N's test book. The two mounts repeat the commands.

| Increment in order 00, 01, 02, 10, 11, 12, 20, 21, 22 | Frequencies inferred from two squares |
|---|---|
| Independent | $(4,3,3,1,1,1,1,1,1)/16$ |
| Paired | $(16,7,7,1,4,4,1,4,4)/48$ |

For a linear question in $A,B$ the normalized correlation of its centred zero indicator is $(3p-1)/2$ with $p$ the probability its increment is zero. Both rows give $7/16$ for A and $1/16$ for B. For $A+B$ and $A-B$ the result changes from $1/16$ to $1/4$. This agrees with the [independent reading at N](../../half_step/README.md). The rates are identifiable in the pooled records even when the donor table is withheld. They depend on the drive.

## A finite inverse

For each possible increment form a column by counting $(Q(s),Q(s+d))$ over all nine starts. The 25 rows by nine columns have rank nine. Repeat with increment pairs and three squares. The 125 rows by 81 columns have rank **76**. Every column sums to nine, so the missing directions already preserve normalization. The shorter histograms are sums of these rows on the same windows.

Let the neighbours also report whether $X$ was positive at the start whenever the first square was one. Five extra counts suffice. Each entry below counts occurrences of the indicated triple with the additional answer **yes**.

| Three squares | Independent | Paired |
|---|---:|---:|
| 1,1,1 | 40 | 600 |
| 1,1,2 | 16 | 120 |
| 1,1,5 | 20 | 216 |
| 1,1,9 | 6 | 84 |
| 1,2,5 | 6 | 19 |

Adding these five rows gives rank 81. The [exact elimination](check.py) therefore determines every joint increment count, which predicts the three readings at N by adding the increments to each start. Five further scalar linear counts are necessary on the unrestricted positive interior by the rank deficit. Both recovered joint tables factor as products of the inferred one-step frequencies. This tests independence for adjacent increments only.

## A drive invisible to the three squares

Use the independent table's numerator vector $c$ above. The integer matrix $H$ in the [reader](check.py) supplies an explicit alternative joint law

$$
P(i,j)=(c_i c_j+H_{ij})/256.
$$

All entries are nonnegative. Every row and column sum of $H$ vanishes, and its flattened vector is in the kernel of all 125 triple counts. Yet two successive increments 01,01 now have count 10 per 256 starts at a given report. Their reversed changes 02,02 have count 8. Originally both counts were 9. The extra count in the row 1,1,2 drops from 16 to 14. Every shift has a realizing command in the calibration, so reweighting command pairs can realize this alternative. This is a mathematical control.

For a stationary continuation let the increments follow a Markov chain with transition probabilities $16P(i,j)/c_i$ and choose the initial report independently and uniformly. The original independent continuation predicts normalized correlation $5521/200704$ for $Q$ at lag three. The alternative gives $955/28672$. The [two-lag test](../README.md#predictions-for-the-squares) alone would miss this difference, even if every triple of squares were checked. Both third lags are predictions under the given continuations. Earlier signed comparisons already distinguish these preparations.

Run `python3 -IBS check.py` here. The reader verifies the archive digests, reconstructs the leaf intervals and uses N’s own book to check the inverse. It assumes the calibrated instrument, common increment law across starting reports and uniform exposure to those starts. No physical energy or elapsed time per command is inferred.
