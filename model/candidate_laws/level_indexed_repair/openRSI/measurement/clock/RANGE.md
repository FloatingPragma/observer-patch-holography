# Which measurements can the buyer keep with a count?

**2a · The exact range.** Use the [three-sign junction](README.md) and independent draws from any one unknown mixture of the six opposite pairs of poles. A laboratory can process all private first receipts, using independent random choices, without a source label. The public record consists of a finite outcome and the count of draws. Require the frequency of every such joint event to be affine in the same three measured coordinates over **all mixtures**, including mixtures formed afresh on each write. An event with this property respects mixtures and agrees across preparations with identical coordinates. This is a testable restriction on the detector. It does not follow just from balance of one marginal.

Write

$$
u=(Z,L-R,M-N),\quad H=\operatorname{diag}(1,\sqrt3,\sqrt3),\quad s=H^{-1}u,\qquad
A=\begin{pmatrix}1&-1&1\\1&1&1\\1&-1&-1\\1&1&-1\\4&0&0\end{pmatrix}.
$$

Here $Z,L,R,M,N$ are the signed means at settings $0,1,2,4,7$. Use splits in order $1,2,5,6,7$. Define the centrally symmetric polytope

$$K=\{H A^\top g/8:\ |g_v|\le1\}.$$

For a finite list of affine frequencies $p_i+r_i\cdot s$ summing to one, **the following condition is necessary and sufficient** to report them as the outcome marginal, keeping the count as above:

$$
p_i\ge0,\qquad r_i\in p_i K\qquad\text{for each }i.
$$

This holds for any almost surely finite number of draws. The whole range is attained with **two**. If there is a fixed upper bound on draws, the same necessity holds even if the buyer discards the count. The result extends the [single instruction calculation](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/joint_answers/balance/EFFECTS.md) from binary questions to whole measurements, including simultaneous refinements of several events.

## Why even a long sequence has this limit

Let $f$ give the unsigned split weights and $w$ the differences of positive and negative initial product weights. At each product the four sign orientations are equally weighted. The [calibration](PREPARATION.md) gives $w=Au/8$. The affine hull of the enrolled distributions is **all** such $(f,w)$ with $\sum_v f_v=1$. Indeed the six opposite averages give unsigned rows of rank five with $w=0$, and the differences within pairs span all three signed directions. The [checker](effects.py) uses the six measured tables. The Z, L and M directions alone are independent.

For an event that finishes on draw $n$, its probability is a polynomial of degree at most $n$ in the ticket probabilities. Sum over strings of $n$ instructions, multiplying their probabilities by the conditional chance of the event under the laboratory program. The coefficients can include all earlier decisions. A bounded program can be padded with unread draws. A polynomial agreeing with an affine expression over all mixtures agrees throughout their affine hull by the polynomial identity on a relative open set.

Every point of this hull with $f_v\ge |w_v|$ is an actual nonnegative instruction distribution. The program still has a nonnegative probability of that event on it, even if that distribution fails the qubit test. Every $w$ in the image of $A$ with $\|w\|_1\le1$ is possible by distributing any spare mass among the splits. Therefore an affine event $p+r\cdot s$ satisfies

$$
 |r\cdot s|\le p\qquad\text{whenever }\|AHs/8\|_1\le1.
$$

Indeed both signs of $w$ are possible. By homogeneity $r\cdot s\le p\|AHs/8\|_1$ everywhere. The right side is the support function of $pK$. Separation gives $r\in pK$. For unbounded stopping apply this at each count, then add. The probabilities at $s=0$ sum to one, and the vectors are absolutely summable since $K$ is bounded. Convexity and closure give the same condition on the marginal.

## How to implement every passing list

The image of the 32 sign corners of the five-dimensional cube has just **18 directions needed** for the convex hull. In units $H/8$, write $a=A^\top g$ for such a corner. Keep those with $a_1^2+3a_2^2+3a_3^2=64$ or $60$. The rest are on the Z segment or in the convex hull of the directions of length one. The [exact check](effects.py) verifies this by taking midpoints at fixed first coordinate and interpolating between those coordinates. In particular $K$ lies in the unit ball. Each event therefore has a positive qubit effect $p_i I+r_i\cdot\sigma$, and the effects sum to identity.

Split each nonzero outcome into parts so that $r_i=p_i H A^\top g_i/8$ for a kept corner. Merge the parts again at the end. At split $v$ and initial product $\sigma_0=\pm1$, assign weights

$$
b_i=p_i(1+\sigma_0 g_{iv}),\qquad
c=\sum_i b_i=1+\sigma_0 d_v,\qquad d=\sum_i p_i g_i.
$$

They are nonnegative with means $p_i+r_i\cdot s$. On a single instruction the weights need not sum to one. They obey **$1/2\le c\le3/2$**. To see this, for every kept corner $(g,a)$ check the following finite inequalities. For $v\ne7$ put $(1,b,h)=A_v$. Then

$$
12g_v\le6+a_1+3b a_2+3h a_3,\qquad 6g_7\le2+a_1.
$$

Average with weights $p_i$. The terms in $a$ cancel since $\sum_i r_i=0$. Negating every corner proves the opposite inequalities. This bounds $|d_v|$ by $1/2$ and $|d_7|$ by $1/3$.

Take two independent writes A and B. Select A with probability $(1+c_A-c_B)/2$, otherwise B. This lies in $[0,1]$. On the selected write report $i$ with probability $b_i/c$. Since $\mathbb E c_B=1$, the conditional probability of selecting A given A is $c_A/2$. Thus A contributes half the desired frequency and B contributes the rest. The buyer records two writes on every trial. The [trine](README.md) proves that a cap of two is sometimes necessary.

## Which part of the quantum prediction is accessible?

The distance from the origin to the nearest facet of $K$ is $\sqrt{3/8}$. A facet of this sum of line segments has two independent generators in its plane. For each pair of rows of $A$ with cross product $h$, use the normal $H^{-1}h$. The squared distance is

$$
\frac{3\|Ah\|_1^2}{64(3h_1^2+h_2^2+h_3^2)}.
$$

The ten pairs give $3/8$ six times and $3/4$ four times, counting repeated normals. The transverse normal proportional to $(0,1,1)$ realizes the smaller value. Consequently shrinking every qubit effect $p_i I+r_i\cdot\sigma$ to $p_i I+\lambda r_i\cdot\sigma$ works for **every** measurement precisely for $0\le\lambda\le\sqrt{3/8}$. A sharp binary question along that normal witnesses failure above the limit.

For [PC-009505](../README.md) the condition can be applied to a proposed joint measurement as well as to each marginal. A witness for a compatible set is a nonnegative decomposition of its parent outcomes into the 18 directions with the required marginals. These are linear constraints. The converse holds for parents with the stated public record condition. A sufficient reduction in contrast to realize every parent can change which sets are incompatible. The bound alone does not transfer the full qubit construction to the junction.

The [operational Born theorem](../../../../../../Lean/EventAlgebra/OperationalBornBridge.lean) requires a joint implementation of **every** coexistent pair of effects. Here a gap remains even for one effect and zero. In particular the [two-step phase bound](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/joint_answers/balance/CLOCK.md) still applies to affine intermediate measurements under its fixed-Z and identical-step hypotheses. Repeating independent writes cannot remove its $3/16$ discrepancy while retaining this record condition. This result is specific to the chosen preparations and access rules. The final microscopic law remains open.
