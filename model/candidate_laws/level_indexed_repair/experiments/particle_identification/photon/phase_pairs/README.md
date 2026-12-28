# What the three apertures say about two coherent components

**The twelve preparations already predict which shutter can register each arrival.** Only three preparations ever reach observer 160. Each succeeds through exactly one mouth. This gives a sharper test than combining the twelve into a single rate. It also gives a quantitative target for an experiment using a coherent source.

## 2a · Resolve the release settings before averaging

This is a further reading of the [three-aperture records](../three_apertures/README.md) on prepared Level 202. From source 1940 the laboratory enrolls six sectors in both senses. A hit is the payment from 417 followed by 167 on 160’s second credit. A miss has 167 on its first credit. The [reader](check.py) pairs the bilateral words, preserves the enrollment setting for the comparison and withholds it from 160.

| Setting (sector, sense) | A alone | B alone | C alone | Other shutter combinations |
| --- | ---: | ---: | ---: | --- |
| (2, −1) | 1 | 0 | 0 | Hit exactly when A is open |
| (3, −1) | 0 | 1 | 0 | Hit exactly when B is open |
| (4, −1) | 0 | 0 | 1 | Hit exactly when C is open |
| Other nine settings | 0 | 0 | 0 | No hit |

All 96 primary comparisons obey this table. There are eight dark controls. Filling a separate vacancy at 2038 gives four hits on the A+C control, compared with two before. The table is exact for the deterministic programs. A single observation of a sampled source would not give its probability.

**A stronger bound on a common amplitude pattern.** The pooled [two-thirds bound](../three_apertures/README.md#which-interference-description-fits) uses the eight totals and assumes other additive amplitude patterns mixed incoherently. Arbitrary responses that vary with the shutters need not obey that bound. Now require a description to fit the settings separately. A fixed triple may have a different nonnegative intensity multiplier at each setting, with any additional responses added incoherently. Every zero in a single-mouth column forces the triple's contribution there to vanish. A triple with two or three nonzero entries consequently contributes **nothing**. A triple confined to one mouth can account for at most **one third** of the summed singles. This is sharp. Three separate one-mouth patterns reproduce the table.

This sharp example uses three independently accepted modes. If three *orthogonal unit inputs* had one common contractive transfer $T$, the three unit successes would require $T^*T=I$ on their span. Indeed $I-T^*T$ is positive and has expectation zero on each, hence annihilates each. A detector with only two output modes would give a sum of successes at most two by the trace bound. Orthogonality, a common transfer and that mode limit are separate physical hypotheses. An inclusive detector can accept all three routes.

More generally, suppose each mouth supplies a vector at each setting, with a fixed detector and shutters that just remove contributions. An absent single has zero vector norm. At most one vector survives per setting, regardless of the number of modes. Relative phase shifts alone cannot change any hit rate. Equivalently the three columns have disjoint support in the direct sum over recorded settings. The same argument applies to unresolved mixtures by positivity. Coherently combining different settings would require another preparation.

## A test for a new source

Suppose an independently coherent input repeats the **pooled** singles $q=1/12$ and pairs $2q$ at a fixed common detector. Ask whether each mouth contributes a fixed complex vector in at most two dimensions, such as two polarization components with all other modes matched. Require stable detector coupling and additive amplitudes under shutter changes. This is a conditional prediction. No such common preparation or phase operation is established by the aperture archive.

For each ordered pair BC, CA, AB, multiply the second amplitude by $-i$ and then by $+i$ on matched trials. Divide the difference of the two unconditional probabilities by $4q$. Call the three resulting numbers $h$. Then

$$
h_{BC}^2+h_{CA}^2+h_{AB}^2=1 .
$$

Thus at least one pair has an absolute rate difference of **at least $1/(3\sqrt3)$**, about 19.25 percentage points. All three differences vanish for the unchanged route ensemble under the phase-only hypothesis above.

**Proof.** Normalize the three vectors to unit length. Write their complex Gram matrix as $R+iK$, with $R$ real symmetric and $K$ real skew. The unshifted pairs give $R=I$. The two phase settings measure $h=(K_{BC},K_{CA},K_{AB})$. Three vectors in two complex dimensions give determinant zero. Expansion yields

$$
0=\det(R+iK)=\det R-h^\mathsf{T} R h .
$$

The lower bound on the largest contrast is sharp. Set all three entries of $h$ to $1/\sqrt3$. The resulting $I+iK$ has eigenvalues 0, 1 and 2, so it is a Gram matrix of three vectors in two complex dimensions. Three orthogonal vectors in a larger space give zero contrast. The two-dimensional prediction can be realized, for example by the vectors $(1,0),(i,0),(0,1)$ scaled by $\sqrt q$. Observing the predicted contrast would still leave the physical identity and number of the excitation to establish.

**Calibration tolerance.** For unequal singles normalize each pair difference by $4\sqrt{P_iP_j}$. If every unshifted normalized real overlap has magnitude at most $\epsilon<1/2$, the smallest eigenvalue of $R$ is at least $1-2\epsilon$ by the row-sum bound. Dividing the determinant identity by the largest eigenvalue gives $\|h\|^2\ge(1-2\epsilon)^2$. Compare this with an upper bound on the sum of squared contrasts including count uncertainty, phase error and detector losses. Keep all trials in the normalization. The direction and size of a physical phase shift need a separate reference.

Run `python3 -IBS check.py` for the archived readings, support bound, rational two-mode controls and determinant checks.
