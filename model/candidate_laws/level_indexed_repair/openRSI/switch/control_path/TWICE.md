# Can a reader do better with two records of the same choice?

**2a · Conditional detector test for level-indexed repair v0.1.** A reader who sees two independent encodings of the same fair arm choice guesses it with optimal probability **0.678283** in the [pure memory proposal](DISCRIMINATION.md). A classical reader with full access to both registers and the same two single-register response tables can reach **at least 0.684561**. The classical bound is sharp. This comparison uses guesses alone, with no measurement of absolute entropy.

## What to compare

Use B's L and R labels, with A dating the comparison by receipts from P as in the [recorded preparations](README.md). B keeps the true label. Give a separate reader only the encoded register, withholding A's date, the exterior reports and B's book until the guess is recorded. Choose the query independently after encoding. Compare the reader's report with B's label on each matched trial.

| Single query | Prior probability of L making this query optimal in the pure proposal | Reports L given L | Reports L given R |
|---|---:|---:|---:|
| 1 | 0.461319 | 0.487741 | 0.241618 |
| 2 | 0.676829 | 0.963544 | 0.809717 |

These are predictions rounded to six places. Only the four conditional probabilities are needed. The queries can be tested on balanced trials. Their optimality at the indicated priors is optional.

**Held-out comparison.** Select L or R once with equal probability. Prepare two fresh registers independently conditional on that same label, with the same encoding as in the single trials. Allow the reader to use both together. Register access, independent preparation, the decision rules and any bound on optimal decoding require separate checks. The repair books establish none of these additional detector readings.

**Resolution.** A measured success above 0.67828261 with errors included would exceed the pure prediction under these conditions. To exclude the classical model requires an **upper bound** on its achievable success. A poor guess by one decoder supplies no such bound. Both conclusions require control of side information and of any correlations between the registers beyond their common label.

## Pure prediction

Write $s$ for the [arm overlap](DISCRIMINATION.md) and $D=\sqrt{1-s^2}$. In a basis of the span the two vectors are $(\sqrt{(1+s)/2},\pm\sqrt{(1-s)/2})$, with L positive. A binary query returns the sign of the observable $\cos\theta\,\sigma_x+\sin\theta\,\sigma_z$ using the Pauli matrices. Take $(\cos\theta,\sin\theta)$ equal to $(24/25,-7/25)$ and $(3/5,4/5)$. Write $c_i=D\cos\theta_i$ and $d_i=s\sin\theta_i$. Its two mean reports, scoring L as $+1$ and R as $-1$, are $d_i+c_i$ and $d_i-c_i$.

Use **bias** for twice success minus one. At L prior $(1+z)/2$, the difference of the weighted density matrices is $(z I+D\sigma_x+zs\sigma_z)/2$. Reading the signs of its eigenvalues maximizes bias, since every binary observable has diagonal entries between $-1$ and $1$ in that basis. The sum of absolute eigenvalues is $\sqrt{D^2+s^2z^2}$ for $|z|\le1$. The two queries attain it at $z=D\tan\theta_i/s$. The two independent pure preparations have overlap $s^2$, hence optimal fair bias $\sqrt{1-s^4}$.

## Sharp classical comparison

Let $P,Q$ be the two laws of the full classical output for L and R. Under $\mu=(P+Q)/2$ define $X=(P-Q)/(P+Q)$, omitting null symbols. It has mean zero and lies in $[-1,1]$. A query with conditional mean report $m$ given the symbol has $E m=d_i$ and $E Xm=c_i$. Consequently
$$
 F(z)=E|X+z|\ \ge\ F_0(z)=\max\{|z|,c_1+d_1z,c_2+d_2z\}.
$$
The optimal fair pair bias is the total variation of $P\otimes P$ and $Q\otimes Q$. Substituting $P=(1+X)\mu$ and $Q=(1-X)\mu$ gives $E|X+X'|$ for independent draws under $\mu$.

A three-symbol register realizes $F_0$. The entries in the second row below are signed masses. Divide by the first row to obtain the corresponding $X_0$.

| | Low | Middle | High |
|---|---:|---:|---:|
| $2\mu_0$ | $1-d_2$ | $d_2-d_1$ | $1+d_1$ |
| $2\mu_0 X_0$ | $-c_2$ | $c_2-c_1$ | $c_1$ |

All probabilities in $\mu_0(1\pm X_0)$ are nonnegative. Report L on High for query 1 and on Middle or High for query 2. These give the table exactly before rounding. In ascending order $X_0$ is approximately $-0.6784,-0.0884,0.3375$. Thus every threshold on $X_0$ is one of these queries or a constant guess, proving $E|X_0+z|=F_0(z)$. Substituting one independent draw at a time gives
$$
 E|X+X'|\ge E|X_0+X'|\ge E|X_0+X'_0|.
$$
For the last pair the optimal report is L on High–High and on High–Middle in either order. Its bias is $c_2(1+d_1)+c_1(d_2-d_1)$, giving success between 0.68456146 and 0.68456147. This register also shows why the single trials alone cannot decide the issue.

**Allowance for errors.** If each single conditional probability differs from its target by at most $\epsilon$, each line $c_i+d_i z$ changes by at most $2\epsilon$ on $[-1,1]$, by taking the two prior weights. Each of the two substitutions loses at most $2\epsilon$ in bias. The classical success floor drops by at most $2\epsilon$. Thus an independent upper bound at most the pure success plus $\eta$ excludes the stated classical model if $2\epsilon+\eta<0.00627885$. For example, 0.002 for each tolerance suffices. Include statistical, calibration and rounding uncertainties.

## How close are these two settings to optimal?

Maximize the guaranteed classical pair bias over **two binary single queries** for this pure proposal. One can restrict to angles in $[-\arcsin s,\arcsin s]$. After flipping the output if necessary take $c\ge0$. At fixed $d$ the constraints $c+dz\le\sqrt{D^2+s^2z^2}$ give $c\le D\sqrt{1-(d/s)^2}$ for $|d|\le s^2$ by minimizing over $z$. A projective query attains this. Smaller $c$ follows by mixing with an independent coin of mean $d$. Beyond this range $c\le1-|d|$, attainable by mixing the endpoint query with a constant. Such postprocessing cannot increase the guaranteed floor.

Order the two angles $u\le t$ with $t\ge|u|$ by interchanging labels if needed. Both response lines touch the pure bias curve. Their maximum with $|z|$ is realized by the same three-symbol construction, since its successive slope jumps are twice the masses at the negated values of $X_0$. Equal angles reduce to two symbols. The middle value is nonpositive. In the optimal pair test either High suffices, two Highs are required, or High–Middle also qualifies but High–Low fails. The first two biases are $D\cos u(1\pm s\sin u)$, at most $D\sqrt{1+s^2}$ by Cauchy. The third divided by $D$ is
$$
 \cos t+s\sin(u+t)-s\sin u\cos u .
$$
For $x=\sin u$ its unrestricted maximum over $t$ is
$$
 g(x)=\sqrt{1+2sx+s^2}-sx\sqrt{1-x^2},
 \qquad \tan t=\frac{s\cos u}{1+sx}.
$$
For $-s\le x\le0$ this angle belongs to $[|u|,\arcsin s]$. For $x>0$ it qualifies only while $s(1-2x^2)\ge x$, beyond which the best choice is $t=u$.

On $|x|<1/\sqrt2$ the sign of $g'$ equals the sign of
$$
 \frac{1-x^2}{(1-2x^2)^2}-1-s^2-2sx.
$$
This function is strictly convex by the positive even power series of its fraction, negative at zero and divergent at both ends. Hence the negative root is a maximum of $g$ and the positive root a minimum. Outside this interval $g'>0$. On the allowed positive range the endpoints give at most $\sqrt{1+s^2}$. The negative root gives $\sin u\approx-0.300193$ and $\sin t\approx0.792369$. The High–Middle rule there achieves bias between 0.36927912 and 0.36927915, above the other two rules. The rational settings used in the table lose less than 0.00008 in guaranteed success.

Run `python3 -IBS twice.py` for rational enclosures, the three-symbol control, all nine ordered pairs and the optimum. The pure encoding and quantum readout remain supplied hypotheses.
