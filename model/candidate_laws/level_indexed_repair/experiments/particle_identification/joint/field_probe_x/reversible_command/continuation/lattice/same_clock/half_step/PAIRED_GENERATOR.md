# Three proposed clocks agree on every measured triple

**2a · Two bounded Level 202 placements · [Paired drive](README.md).** N (33358336) records two ternary readings A and B every 14 new receipts. In **9,558 of 20,736** two-command windows, A ends where it started. Three different distributions of elapsed times for a proposed quantum evolution give that count and every other three-reading count. They give different predictions if the middle measurement can be prevented. [Exact check](paired_generator.py) · [Books](books.json.gz)

Use a fixed Euclidean unit per command. Take the generator $H=-\log T$ of the [positive transfer](PROOF.md#at-the-enrolled-cuts). Represent the nine reports by orthonormal vectors. After a sharp reading $x$ the preparation is the vector for $x$. For a real duration $t$ use the transition probabilities $|\exp(-itH)_{yx}|^2$, with the action scale in the unit of $t$. Sharp conditioning, these probabilities and the timing distribution are hypotheses.

## What one fixed interval cannot reproduce

The first-lag correlations of the centred contrasts $3[q=0]-1$ for $q=A,B,A+B$ are $r=(7/16,1/16,1/4)$. Assume the same factor on $A-B$ as on $A+B$. Write $\theta=t\log 4$ and $\alpha=t\log(16/7)$. In the Fourier basis on the ternary pairs the phases on the constant, A, B and mixed contrasts are $1,e^{-i\alpha},e^{-2i\theta},e^{-i\theta}$. Squaring the entry magnitudes convolves the phases with their conjugates. The resulting contrast factors obey

$$
9f_A=3+2\cos\alpha+4\cos\theta,\qquad
9f_B=3+2\cos(2\theta)+4\cos(\alpha-\theta),
$$
$$
9f_C=1+4\cos\theta+2\cos(\alpha-\theta)+2\cos(\alpha-2\theta)
$$

for either mixed question C. These factors determine the conditional matrix by the same projections as T.

At **every** fixed duration, at least one factor misses its target by more than $1/90$. Even freeing $\alpha$ leaves the obstruction. To check this put $u=\cos\alpha$, $v=\cos\theta$, $z=\cos(\alpha-\theta)$. Their Gram determinant requires $u^2+v^2+z^2-2uvz=1$. If all errors were at most $1/90$, each expression below would have magnitude at most $1/20$.

$$
u+2v-15/32,\qquad 2v^2+2z+7/32,\qquad 2v+(1+2v)z-u-5/8.
$$

The reader divides $[-1,1]$ for $v$ into 512 intervals. It bounds $u,z$ by the first two expressions and checks that the third, the Gram identity or the unit bounds fail on every interval.

A duration drawn independently of the starting report and then held for **both** commands also fails. If it fits the first lags, the second lags with a middle sharp reading sum to $\sum_i\mathbb E f_i^2=\sum_i r_i^2+\mathbb E\sum_i(f_i-r_i)^2$, exceeding the measured sum by more than $1/8100$.

**Any fitting clock has a long tail.** Set $g=-f_A+2f_B+f_C+1/16$. Its mean must vanish. The reader bounds it above $3/100$ on 65 equally spaced points through $44/7$ radians. From the cosine formulas and $1/2<\alpha/\theta<1$, $|g''|<4$. Linear interpolation therefore gives $g>1/40$ on the entire interval. Everywhere $g\ge-39/16$ because each factor is between $-1/2$ and one. Thus more than $2/197$ of the weight must exceed $44/7$, over a full turn of the mixed contrast. Durations here are external to the starting report.

## Fresh elapsed times

Instead draw a new independent $\theta$ each command. On each row choose the four weights by solving $\sum p_j=1$ and $\sum p_j f_i(\theta_j)=r_i$ for all three questions. The code encloses the determinants with rational bounds and verifies strictly positive weights. Entries below are truncated.

| Phase choices in radians | Weights | Predicted A repetition without middle registration |
|---|---|---|
| 1, 5, 7, 8 | .17239371, .46027480, .34086669, .02646478 | .65384 |
| 5, 8, 13, 14 | .13141271, .52861783, .33782629, .00214314 | .48639 |
| 5, 6, 7, 13 | .40420015, .34040657, .21294437, .04244888 | .73643 |

With the middle registration each law gives the transfer T. Using the uniform starting census this predicts the fourth contrast, all second lags and all 729 triple counts on each mounting. These are retrospective checks of one programmed census. An [equilibrium reversible diffusion](PROOF.md#could-independent-timing-noise-rescue-a-common-calibration) cannot do this under the stated assumptions. The discrete command process also fits. The [original independent drive](../real_time/README.md) fails a common-generator test even with variable durations.

**A distinguishing operation.** Prevent the middle projection while preserving both successive evolutions and elapsed-time laws. The propagators then compose before squaring. Average $(1+2f_A(\theta_j+\theta_k))/3$ with weights $p_jp_k$ to get the last column, within $0.00001$ above each entry. With the projection the corresponding answer is $(1+2r_A^2)/3=59/128$. Simply ignoring a recorded answer gives the latter. This detector has no independently established operation removing the registration. A shared 14-receipt spacing does not establish a distribution of physical durations, a wave or a physical energy.

## A comparison independent of the fitted times

If the apparatus could prevent all intermediate registrations, let $R_j$ be the probability that B repeats between endpoints $j$ commands apart. Keep the same evolution with stationary intervals independent of the initial report. Intervals may be correlated. Let $k_j=(9R_j-5)/4$. The formula for $f_B$ makes $k_j$ the average of $(\cos(2\theta)+2\cos(\alpha-\theta))/3$ for the elapsed angle over $j$ commands. At four dates the matrix with entries $k_{|i-j|}$ is positive semidefinite. Each cosine of a difference is a dot product of two unit vectors.

Keep the measured one-command value $R_1=3/8$. Testing the matrix on four ones gives $4+6k_1+4k_2+2k_3\ge0$. Hence **one of $R_2,R_3$ must reach at least $95/216$**. If $R_2$ still equals $43/128$, testing $(1,x,x,1)$ at $x=-(k_1+k_2)/(1+k_1)$ gives $k_3\ge(k_1+k_2)^2/(1+k_1)-1$. Now $R_3\ge27937/38912$, over 71%. Repeated sharp registration with fresh tickets predicts $683/2048$, just over 33%. This is a prospective physical test. Erasing a notebook line cannot implement it.

Run `python3 -IBS paired_generator.py` here. The reader decodes N's signed book on both placements with the original calibration.

[A paid middle inquiry](blind/README.md) reveals a distinction absent from the ten books when the inquiry is left out. Its extra receipts and altered schedule limit what it establishes about these clock laws.
