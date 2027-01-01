# Can one decay predict a real-time reading?

**2a · Driven Level 202 experiment, two bounded mountings.** After observer N reads $(A,B)=(0,0)$, A changes at the next cut **96 times in 256**. A proposed identification of the Euclidean decay with real-time motion permits **at most one third**, whatever the conversion between their units. A control with exactly the same contrast moments admits such an identification.

[A test with two more observers](probe/README.md) allows random durations. One distribution fits three command weightings and predicts W’s and Z’s readings. The fourth falls below the sharp lower bound for every such fit.

[An unforced ring](free/README.md) gives a separate test on two clocks of observer 0. Work measurements fix the circulation sequence. Both clocks fail a necessary inequality for a positive Euclidean transfer.

## One comparison

Use [the independent commands](../../README.md) and [the signed books](../later.json.gz). N is 33358336. After commissioning, mark each 14th new receipt on N’s own clock. At each mark give the joint answer a score $f$.

| Answer | (0,0) | (0,1) | (0,2) | A different from 0 |
|---|---:|---:|---:|---:|
| Score | 2 | −1 | −1 | 0 |

Across the 2,304 two-command windows, each answer occurs 256 times at each position. Sum the products of the starting score with the score zero, one and two intervals later. The three sums are **1,536, 96 and 6**. Dividing by the first gives $1,r,r^2$ with $r=1/16$.

Reserve the count of changes of A after (0,0) for comparison. The argument below uses only those three sums and the uniform frequencies. This is a retrospective test on a programmed census. The same books contribute to both statistics and the mountings repeat the commands.

## What the identification would imply

Assume the following on these same cuts.

* The nine sharp answers have orthonormal conditioned vectors $e_{ab}$. The normalized score vector is $v=(2e_{00}-e_{01}-e_{02})/\sqrt6$. Its three normalized moments are $\langle v,K^jv\rangle$ for $j=0,1,2$, with $K=\exp(-sH)$, $s>0$, for a nonnegative self-adjoint generator $H$. Additional degrees of freedom are allowed.
* When N gets (0,0), the subsequent real-time preparation is $e_{00}$. It evolves by $\exp(-itH)$ with the same generator, in units absorbing the action scale. The effect $D$ asking whether A differs from 0 satisfies $0\le D\le I$ and gives zero on all three $e_{0b}$ at time zero. Use the same effect at the next cut. The duration may vary with the initial answer or be drawn independently of the dynamics. It must be fixed before scoring the destination, with no additional intervention or selection by outcome.

The measured equality gives $\|(K-rI)v\|^2=0$. Since the exponential is injective on real energies, $Hv=(-\log r/s)v$. Thus $v$ acquires just a phase at **every** real duration. The same implication holds for a common average of Euclidean exponentials over independent identically distributed nonnegative intervals with positive probability of positive duration. Its scalar function of energy is strictly decreasing.

Positivity gives $Dv=0$. Write $e_{00}=\sqrt{2/3}\,v+w$, with $\|w\|^2=1/3$. Only the evolved $w$ can contribute to a change of A. Its squared norm bounds the probability by $1/3$, also after averaging durations. **The observed $3/8$ exceeds the bound by $1/24$.** Relabeling the starting answer gives the same excess in each of the nine cases.

**A stronger check with the A correlation included.** Also require the same moment rule on the constant and the score $3[A=0]-1$. Their normalized moments are $(1,1,1)$ and $(1,7/16,49/256)$. Thus the constant direction is fixed and the A contrast takes some phase $u$. The remainder $w=(e_{00}+e_{01}+e_{02})/3$ has coefficient $1/9$ on each answer from its constant component. Its other component is proportional to the A contrast. At each of the six answers with different A, the evolved coefficient is $(1-u)/9$. The total probability of a change is bounded by $6(2/9)^2=8/27$.

## A control that passes

Reweight the same windows by the product of the four selected donor weights for the two commands, with N,W,P,Z given 0,1,1,2 as in [the donor control](../../MODES.md). Keep the repeated use of the second donor within each command. The three sums stay fixed. A now changes **zero** times.

Let $P$ average over B at fixed A. Take $H=(\log 16)(I-P)$ and Euclidean interval one. Then $K=P+(I-P)/16$. The real propagator is $P+e^{-i\theta}(I-P)$ with $\theta=t\log 16$. Choose $\cos\theta=-13/32$. Its squared entry magnitudes equal the entries of $K$, namely $3/8$ for repetition, $5/16$ for each other B at the same A, and zero otherwise. Sharp conditioning at each cut reproduces all 729 triple counts, including the zeros.

Run `python3 -IBS check.py` here to [verify both counts](check.py). This excludes the direct common-generator interpretation of the original driven readings under the stated conditioning. The [classical diffusion](../../MODES.md) still fits. Other post-measurement preparations, continuing inputs, and a distinct real-time detector remain open. No physical energy or clock unit is inferred.
