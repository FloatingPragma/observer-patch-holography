# Can a different clock turn N’s two decays into the quiet scalar?

**2a and 2b · Level-indexed repair v0.1.** Observer N (33358336) reads two counters every 14 receipts. Suppose N chooses any fixed nonconstant real function of the pair, including a product. Can its covariance have the shape that the quiet scalar predicts at the centre of a static patch? **The covariance magnitudes at five successive dates rule this out** under the independent drive below. This requires repeated preparations to estimate the correlations. N can assign any strictly increasing dates to those readings and a different positive detector gain to each. The comparison uses the same dates and gains across repetitions.

## What N measures and what we extend

The [two bounded Level 202 mountings](../README.md) use a supplied sequence of grants and a controller restoring the clock interval. From its own payments N recovers the two counters $(A,B)$. The [longer books](../same_clock/later.json.gz) cover 2,304 ordered pairs of commands per mounting, counting all nine starting reports. The [reader](../same_clock/held.py) checks every three-report frequency. The two normalized correlations through lag two are $(7/16,49/256)$ and $(1/16,1/256)$.

For longer predictions start with a uniform report and draw each successive command independently and uniformly from the 16 choices, continuing the same controller. By the [checked transition counts and orthogonal projections](../MODES.md), the centred covariance of any such function is

$$
C_k=\alpha r^k+\beta s^k,\qquad r=7/16,\quad s=1/16 .
$$

Here $\alpha$ is the variance of the mean given $A$ and $\beta$ the variance of the residual. Both are nonnegative and their sum is positive. Every mixture is possible by adding suitably scaled centred functions of the two separate counters. Lags three and higher are predictions under that enrollment. Counting arbitrary longer stretches of the archived tour would use different weights.

## A prediction without clock spacing

Use the [common scalar calibration in the spacetime paper](../../../../../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2283-L2315). At separated readings at the centre, write $m_i=\exp(-2t_i)$ for the optical delay, with $t_i$ increasing. Allow an extra detector gain $g_i>0$. The quiet prediction is

$$
K_{ij}=-\frac{g_i g_j m_i m_j}{(m_i-m_j)^2}.
$$

Its sign already differs from $C_k>0$. Even reversing the sign convention for the whole table leaves a test. Put $d_{ij}=1/\sqrt{|K_{ij}|}$ for $i<j$. This is $m_i-m_j$ divided by $\sqrt{g_i m_i g_j m_j}$. Expanding products of differences gives

$$
d_{13}d_{24}=d_{12}d_{34}+d_{14}d_{23}.
$$

Every term has the same gain factor. Five pair readings predict the sixth. The same identity must hold on every ordered quadruple.

## Why five cuts suffice

Try the magnitudes $C_k$. Normalize the one-step distance to one and write $a=C_2/C_1$, so $s\le a\le r$. The two-step distance is $1/\sqrt a$. On dates 1,2,3,4 the identity gives the three-step distance $1/a-1$. On dates 1,2,3,5 it gives the four-step distance $(1-2a)/a^{3/2}$. Both are positive. Thus

$$
\frac{C_3}{C_1}=\frac{a^2}{(1-a)^2},\qquad
\frac{C_4}{C_1}=\frac{a^3}{(1-2a)^2}.
$$

For either pure decay the first ratio is actually $a^2$. For mixtures the measured transfer gives $(128a-7)/256$ and $(114a-7)/512$ respectively, by linear interpolation between $s$ and $r$. Hence both polynomials would have to vanish.

$$
p=(128a-7)(1-a)^2-256a^2,\qquad
q=(114a-7)(1-2a)^2-512a^3 .
$$

But $q-p=a^2(35-184a)$ and $p(35/184)=1645399/778688$.

**Four cuts can agree.** The signs of $p$ at $1/16,1/8,1/4$ are negative, positive, negative. At either intervening root choose equal spacing $h>0$ in $t$ with $2\cosh h=1/\sqrt a$. With constant gain the quiet distances are proportional to $\sinh(kh)$. Their first three ratios to the first distance are exactly $1,1/\sqrt a,1/a-1$. Adjusting one gain scale matches all six magnitudes. This shows why the fifth cut matters when the mixture is free.

## Independent check with finite detector windows

Take six ordered, strictly separated windows. Form the matrix of covariance magnitudes between the first three and the last three **in reverse order**. N’s two decays give rank at most two since each exponential factors into an early and a late term. This survives gains and positive linear averages within each window.

For the quiet scalar the determinant is strictly positive. At point readings remove the positive gains. With $x_i=1/m_i$ on the early side and $y_j=m_j$ on the reversed late side, both lists increase and $0<x_i y_j<1$. Each entry is

$$
\frac{x_i y_j}{(1-x_i y_j)^2}=\sum_{n\ge1} n x_i^n y_j^n.
$$

Apply Cauchy–Binet to partial sums. Each increasing triple of powers contributes a positive multiple of two positive determinants. For either list, factor out the lowest power from each row and write the remaining columns as $1,u,u^b$ with $u$ increasing and $b>1$. Strict convexity gives the sign. The first triple gives a positive lower bound in the limit. Integrating rows and columns against finite nonzero positive responses preserves strict positivity by multilinearity. In real data one still needs an error bound small enough to resolve this determinant.

This excludes one family of driven readings as the quiet scalar. It leaves open other preparations, history-dependent observables and clock assignments varying across trials. It supplies no particle energy or gravitational source.

Run `python3 -IBS check.py` here. The [replay](check.py) uses the archived books, checks the polynomial obstruction and tests a synthetic quiet control with unequal spacings and gains.
