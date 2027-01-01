# When a qubit describes every balanced reading

**2a · A finite result for the [three-receipt experiment](README.md).** One test of the outcome distribution is enough to get a positive matrix for each outcome of an arbitrary finite measurement on the specified source. There is no trace rule in the detector. The proof starts from counts. We also have an explicit positive matrix that **no such detector can implement**. This distinction matters for the [operational Born theorem](../../../../../../../../../../../../../../../../../Lean/EventAlgebra/OperationalBornBridge.lean).

## What is being tested

The [six-setting comparison](ORIENTATIONS.md) checks the equal orientations from the buyer's records with controlled permutations of the input signs.

* One input consists of a split v from 1,2,5,6,7 and three first signs x. A channel may process all the private books as well as the exterior books. For a given instruction its outcome probabilities must be the same in every enrollment. No extra label telling the channel how the instruction was chosen is allowed.
* Use the [six pairs](../../PROOF.md) Z,L,R,M,N,T with the four equally counted orientations at each product. In each pair pool the two opposite preparations equally. Call a measurement balanced if its entire announced outcome has the same distribution across these six pools. Apply the test to the full record available to the stated readers. Checking a marginal does not certify undisclosed information.
* On the [extended preparation domain](splits/README.md) two frequency tests, a fair setting 3 and equal fractions at 5 and 6, suffice in addition to the split and orientation conditions. The result allows arbitrary sign probabilities consistent with those tests. It includes the two timing inputs in the new experiment.

## A matrix from the frequencies

For one outcome average its probability separately over the four orientations of each product at split v. Write the two averages as $p_v+g_v$ and $p_v-g_v$. Balance makes the six weighted averages of $p_v$ equal. The [six distributions](../../completed/PUBLIC.md#why-two-settings-suffice) of v have rank five. All their row sums are one, so every $p_v$ equals the same p. Thus $|g_v|\le\min(p,1-p)$.

Write $u=(Z,L-R,M-N)$ for the signed means on a preparation, and $A$ for the [five by three matrix](splits/README.md#why-the-checks-suffice). Its signed split masses are $A u/8$. The outcome frequency is exactly

$$
p+g^\mathsf{T}Au/8 = p+r\cdot s,\qquad
s=(u_1,u_2/\sqrt3,u_3/\sqrt3),\qquad
r=\operatorname{diag}(1,\sqrt3,\sqrt3) A^\mathsf{T}g/8.
$$

At the 32 sign corners of $[-1,1]^5$, the squared lengths of the image times 64 are 64,60,28,16,0 with counts 10,8,8,4,2. By convexity $|r|\le\min(p,1-p)$. Hence $E=pI+r\cdot\sigma$ is positive and at most identity, where $\sigma$ are three Pauli matrices. The [preparation calculation](splits/README.md) gives $|s|\le1$. The observed frequency is $\operatorname{tr}(\rho E)$ for $\rho=(I+s\cdot\sigma)/2$. For a complete measurement the p values sum to one and each column of g sums to zero. The effects therefore sum to identity. Opposite inputs fix p and the three measured directions span, so this representation of the frequencies is unique in the chosen coordinates.

Conversely a balanced channel on the full instructions can return these outcomes by using probabilities $p\pm g_v$ conditional on product at each split. This statement needs a sampler for general real probabilities. The actual gate uses a deterministic comparison. Equalities of measured probabilities now hold for equal represented effects on this domain. The proof does not require a common density as an additional assumption.

## Which directions the gate adds

For fair binary effects use the signed observable $2E-I$ and describe its vector in coordinates $(z,\sqrt3\,x,\sqrt3\,y)/8$ with integer entries at the sign corners. The ten unit vectors are exactly the earlier five axes and their negatives. The eight with squared length $15/16$ are $(\pm6,\pm2,\pm2)$ in these integer coordinates. The [new operations](README.md) give all eight, allowing reversal of the reported sign. The remaining images lie on the Z segment or in the convex hull of the sharp axes. In particular $(\pm2,\pm2,\pm2)$ mixes the two corresponding midpoints at first coordinate 4 and −4. Thus the measured directions and their mixtures cover the entire binary range of this channel class, with constant replies added for biased effects.

A direct witness uses signed means $m_i$ on each positive pole and half-differences between opposite poles if there is a bias. Form

$$
m_Z+(m_L-m_R+m_M-m_N)/3 .
$$

Its absolute value is at most one on each earlier setting. The [one-release bound](../LIMIT.md) extends this to all adaptive exterior readings of the finished source. The new main setting gives **5/4**. The comparison is made while both relay instructions are still available. This change of access explains the gain.

## A missing question with integer counts

On the qubit representation the signed question $Q=(5Z-4M)/8$ has $Q^2=61I/64$, so both effects $(I\pm Q)/2$ are positive. On Z+ and M+ it predicts 30 and 3 positive readings per 32. It would give 27 per 64 on T+. Every prediction fits the respective census denominator.

But Z+ and M+ share eight identical instructions out of 32. Even access to **all** writer records cannot make their counts differ by more than 24 for a common question on a single instruction. The target differs by 27. A uniform error in positive fractions of less than $3/64$ cannot absorb the gap. Repeating the very same instruction, even with independent apparatus noise, leaves the bound unchanged. This is an obstruction to representing every matrix effect, including before the last gate. It leaves the full effect-realization premise of the Lean theorem open on the reference law.

A preparation control shows the complementary problem. The [sixteen tickets](PLAN.md) that omit split 7 keep both linear frequency tests, yet their assigned squared length is $4/3$. L is certain and R impossible. Every balanced detector above still gives admissible probabilities on those tickets. The instrument alone cannot force the allowed state domain. Also, three independent draws from one unknown pole are a different preparation. Returning the majority of three Z readings is fair on every balanced pair but changes a mean t to $(3t-t^3)/2$. Across Z+,L+,R+ the sum becomes $-3/8$ instead of zero.

[Exact calculation](body.py) · [Limits on a phase clock](CLOCK.md)
