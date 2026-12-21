# Two early cancellation readings and one extra direction

Duet L0 · 2a · OW-06, 08 and 29

**With exact probabilities, two early readings of the joint
preparation suffice to predict the other detector setting.**
At finite precision a competing orientation can imitate both.
Asking observer 15 which way it first turned separates this
particular pair of accounts in the [existing sample](sample.json).

[Joint experiment and definitions](MIXED.md) · [Short inversion](early.py)
· [Inputs and predictions](early.json) · [Precision test](precision.py)
· [Results](precision.json)

## The short inversion

Keep the single-contact calibrations $C,g,h,P_0,P_1$ and the
axis and rate assumptions of the [joint comparison](MIXED.md).
Use only the **joint setting 0** contrasts $u_1,u_2$ on questions
1 and 2. Let $x$ be the unknown squared overlap and let
$\lambda_i=1-\sqrt x,1+\sqrt x,2$. For setting-0 weights $w_i$
put

$$
m_j=\sum_i \frac{w_i\lambda_i^j}{(1+h\lambda_i)(1+g\lambda_i)^2}.
$$

Then $m_0=u_2$, $m_1=(u_1-u_2)/g$. Write the denominator as
$1+a\lambda+b\lambda^2+e\lambda^3$ and set $B=b+4e$.
The three eigenvalues satisfy
$\lambda^3=4\lambda^2-(5-x)\lambda+2(1-x)$.
The zeroth moment of the original weights is $C$, giving

$$
k=(x-5)m_1+2(1-x)m_0,\qquad m_2=(C-m_0-am_1-ek)/B,
$$
$$
m_3=4m_2+k,\qquad m_4=4m_3-(5-x)m_2+2(1-x)m_1 .
$$

The first moment of the original weights requires
$m_1+am_2+bm_3+em_4=2C-P_0$.
For $0\le x\le1$ the derivative of its left side is

$$
\frac{[ae-(5-x)e^2-bB]\,(2m_0-m_1)}{B}+e(m_2-2m_1).
$$

It is negative. Indeed $ae-b^2=-g^2(3h^2+2hg+g^2)$,
$2m_0>m_1$ and $m_2<2m_1$ at both endpoints for the measured
inputs, hence throughout by affinity. The endpoint residuals
are +.00005323 and −.00021293. The unique root gives $x=.2$.
Recover the setting-0 weights from rows $1,\lambda,F_1(\lambda)$
with targets $C,2C-P_0,u_1$. Strict convexity of $F_1$ gives
independence at these three different eigenvalues. The same
three moment differences as in the longer calculation then give
the setting-1 prediction .837059 at question 9. Direct averaging
agrees to $10^{-7}$ on all seven tested ages.

## A competing orientation at finite precision

In the frame of the joint test replace only $b$ by
$(2728,-975,0)/2897$. This is a control within the inference
class. The specified Duet board fixes its own ports. The
alternative is still perpendicular to the opening pole, so all
unsigned single-contact readings agree. Its squared overlap is
.08196244. In the joint preparation the change in setting-0
probability is only $+9.25\times10^{-8}$ at age 1 and
$-1.11\times10^{-7}$ at age 2. Yet the setting-1 change is
+.000302 at age 9 and +.002477 at age 61.

For equal prior odds and 65,536 independent binary draws at
**each** of those two calibration ages, even an optimal decision
has success probability below .500059. For each age use the
upper bound $(q-p)^2/[p(1-p)]$ on the Bernoulli relative entropy
of the alternative $q$ against $p$. Sum over the independent
draws, apply the total variation bound $\sqrt{D/2}$ and halve
the result before adding .5. This is a bound for the proposed
two-age reader. The joint draw in the experiment was at age 9.

## A more informative comparison

At one positive approved turn and strict setting 1 the two
probabilities are .965005 and .983902. To avoid selecting an
exact turn count, retain just the first direction as in the
[signed test](TURNS.md). On the 10-only arm take first sign
positive and strict setting 1. For $n<40$ let $G_n$ be the
turn-count generating function given there. Then the expected
contrast is

$$
\left[C+D_1^T(z\times b)\tan(\pi/6)\right]
\frac{G_n(c)-G_n(0)}{1-G_n(0)}.
$$

The first direction conditions the count to be positive. All
later fair directions contribute powers of $c=\cos(\pi/6)$.
Neither the count nor the full turn word enters the reader.

Pooling both launch signs gives 10,053 hits among 10,946
qualifying records. Summing the conditional predictions over
the observed ages gives 10,063.97 with standard deviation
28.30 under Duet and 10,250.54 with standard deviation 25.30
under the alternative. The observed count is .39 and 7.81
standard deviations below those predictions respectively.
This is a follow-up comparison on the same simulated records.
It distinguishes the specified rival and leaves more general
orientation memories open.
