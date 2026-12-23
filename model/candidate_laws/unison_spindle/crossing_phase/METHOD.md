# Locating a turn with one bit per crossing

## 1 · Substrate

The [reader](records.py) follows each hand using the delivered
load changes and the ordered port visits. An odd pair that
changes loads exchanges hands. At each end the port acts before
the transfer. The sending home has reported a trigger at its
preceding write. That reset prepares the same hand after either
sign in both Unison Spindle and Unison Loom. The receiving home
triggers when the hand arrives. The selection uses the contact
word and the trigger mask. The source of a sample is the
receiving detector, even when two homes verify its delivery.

Use the contrast pulses, opening link, reported load gains and
loop forces in the [original arithmetic](../../unison_loom/archive_math.py).
A [second reader](check.py) follows all the contacts forward,
expands the moving word at an exchange and uses a separate
product gradient and Taylor exponential. Compare the addresses,
writes, both sign columns and every coefficient. Collapsing
the receiving turn also permits a check directly against the
[earlier calculation](../split_clock.py).

## 2a · Observer measurements and effective quantum fields

On the low block let $P$ project onto the marked axis and
$F(t)=P+e^{-it}(I-P)$. Write $U$ for the pulses up to and including
the sending contact, $L$ for the oriented link and $V$ for
subsequent receiving contacts. From reset to sign, the triplet
contribution to the amplitude is

$$
 \tfrac12 [F(C)V F(D)L F(B)U F(A)]_{00}.
$$

Add the doublet contribution
$\tfrac12(-i)^{j\bmod 2} (VLU)_{33}e^{-iH}$ at home $j$,
using the full operators in that expression. The detector
probability is the squared modulus. The three-stage calculation
sets $D=0$. In both cases the variables can be correlated with
each other, including $H$. Only their joint distribution must be
the same across the selected settings in a law. For the probability
bounds assume independent sign trials given the ordinary reports,
with each conditional mean averaged over that distribution.
A shared random timing drawn once for a whole sphere would require
a different sampling analysis. The uncertainty calculation assumes
ideal random draws. Seeds serve reproducibility.

### Bounding a moment without fitting a timing distribution

Let $z$ contain the characters $\exp(-i k\cdot\theta)$ of the
amplitude. The first sixteen indices run through the binary
quadruples with last coordinate zero. The last index selects
$H$. The sign probabilities at all settings have the form
$p(\theta)=p_0+X v(\theta)$ where $v$ lists the cosines and
sines of distinct nonzero index differences, one sign of each.
The three-stage case has 42 real columns and the four-stage
case has 112. For $S=K K^*$ write
$z^* S z=\operatorname{tr} S+h(S)^T v$.
The [calculation](certificate.py) sums equal differences before
forming this matrix.

For any target $f=f_0+g^T v$ and weights $w$, set
$r=X^T w-g-h(S)$. Let a star denote the ordinary angles.
Subtract at those angles. Positivity gives the uniform bound

$$
 f(\theta) \le f_*+\|K^*z_*\|^2
       + w^T(p(\theta)-p_*)
       + 2\sum_\ell \sqrt{r_{\cos,\ell}^2+r_{\sin,\ell}^2}.
$$

Indeed the omitted term is $-\|K^*z\|^2$ and the difference
of two unit complex numbers has magnitude at most two.
The same bound holds after averaging. For a numerical allowance
$\epsilon$ per conditional probability add $\epsilon\|w\|_1$.
This also covers clipping the nominal probabilities at an endpoint.

To choose informative weights use
$D_{ii}=p_{*,i}(1-p_{*,i})+0.01$,
$M=(X^TD^{-1}X)^{-1}$ and $d=g+h(S)$. Try to minimize
$\|K^*z_*\|^2+\sqrt{2\log(1/\alpha)d^TMd}$
over $K$, using $w=D^{-1}XM d$. The choice uses only settings.
The argument above charges the actual residual even for a poor
optimizer or an inaccurate inverse.

### From detector signs to a simultaneous bound

For observed plus bits $Y_i$ multiply the nonnegative factors

$$
 W=\prod_i[1+\lambda w_i(p_{*,i}-Y_i)].
$$

Choose $\lambda>0$ from the nominal variance before seeing
the signs. Cap it so the smallest possible factor is at least
0.05. If the true conditional mean vector is $p$, independence
and $1+x\le e^x$ give
$\mathbb E W\le\exp(-\lambda w^T(p-p_*))$.
Markov's inequality bounds $w^T(p-p_*)$ above by
$(\log(1/\alpha)-\log W)/\lambda$ except with probability
at most $\alpha$. Use $\alpha=0.01/36$ for each of three
functions ($1-\cos x$, $\sin x$ and $-\sin x$), three locations
($A$, $B+D$ and $C$), two placements and two laws. The union
bound needs no independence between these comparisons.

These are circular moments. If one also knows $0\le x\le\pi$,
then $\sin x\le x\le\sin x+(\pi/2)(1-\cos x)$.
For the upper bound the difference vanishes at both ends
and its derivative changes sign once from positive to negative.
This gives a bound on mean rotation on that branch only.
Whole turns leave the low moments unchanged. Even fixing the
doublet by the irrational frequency ratio permits arbitrarily
close repeats at finite precision, by rational approximation
of that ratio.

## 2b · Can the two ends agree on an ambiguous timing?

The [alternative](pairs.py) keeps the complete turn
$t=\pi/6$ and $H=\rho t$ in each direction. Set $b=t/2$.
Seek one $(x,y)$ in $(0,b)^2$ for the two opposite journeys with
$(A,B,D,C)=(x,y,b-y,b-x)$. This puts exactly half the low
turn on the link. Let $f(x,y)$ be the two differences from
the ordinary plus probabilities. Each amplitude is a sum
of characters with each frequency in $\{-1,0,1\}$. Let $K$
now be the larger sum of absolute amplitude coefficients of
the two legs. The amplitude and each first and second partial
derivative have magnitude at most $K$. Each second derivative
of a probability therefore has magnitude at most $4K^2$.

For a proposed centre $s$ and approximate inverse $R$ of its
Jacobian $J$, take a closed square of radius $r$ in max norm
strictly inside the domain. Use the induced matrix norm. The
map $u\mapsto u-R f(u)$ stays inside the square if

$$
 \|R\|(\|f(s)\|+2\epsilon)+
 \|I-RJ\|r+8\|R\|K^2r^2 < r .
$$

The last term follows from the four second partials and the
Taylor factor of one half. The first covers uniform errors at
both timings for continuous probability functions. The code
requires $\|I-RJ\|<0.01$, so $R$ is invertible. Brouwer's
fixed point theorem gives a common zero. At the other detector
phase the predicted probability differs from the central
calculation by at most $4K^2r+\epsilon$ on each leg by the
first derivative bound. All numerical safeguards are conditional
on the stated errors. The floating-point search is not an interval
proof of its arithmetic.

The boxes can depend on the reported settings. On all other
settings the ordinary timing remains available. The two
probabilities on a certified pair determine its whole
conditional binary law under the independent resets. Changing
those timings preserves the original observations, including
the ordinary reports, which receive no feedback from the hands.
A second apparatus can test a timing that remains fixed under
the change. These alternative splits describe the calibrated
hand experiment. No consistency across a spacetime chart has
been imposed. The final law has not been found.
