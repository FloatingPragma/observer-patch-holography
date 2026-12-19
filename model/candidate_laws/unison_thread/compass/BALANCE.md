# Can a change of zero erase the contrast?

**Under one fixed affine response, the answer is no on L3-1573001
and L3-1573003.** Use a different pair of groups from the quartiles.
This permits a completely unknown constant three-component offset.
[Allowing arbitrary responses](FREE_ZERO.md) retains a weaker result
only on 1573003.

[Follow-up plan](BALANCE_PLAN.md) · [Measured records and clocks](LATE.md)
· [Code](balance.py) · [Results](balance.json) · [Finite proof](Balance.lean)
· [Controls](test_action.py)

## 2a · A contrast that removes every constant shift

On each history let $x_t$ be the three-component prediction from
load changes. Subtract its temporal mean. From $\|x_t\|^2$ remove
the orthogonal projection onto the constant, three linear and five
trace-free quadratic columns of $x$. Call the residual $r$.
Let $h=\sum_t\max(r_t,0)$, $w=r/h$ and $\alpha=\|r\|^2/(3h)$.
All three designs have rank nine and positive residual norm.
Then

$$
 \sum w_t=0,\qquad\sum w_t x_t=0,\qquad
 \sum w_t x_tx_t^\top=\alpha I .
$$

The positive and negative parts are two probability mixtures
of actual labels. For a fixed affine mean $Gx_t+b$, the
[finite identity](Balance.lean) gives

$$
 \sum w_t\|Gx_t+b\|^2/12=\alpha\|G\|_F^2/12.
$$

Every change of meter origin cancels. The theorem uses exact
orthogonality. The numerical ranks, residuals and bounds approximate
the real projections. Applying rounded weights to arbitrarily
large offsets would not enforce those identities.

## 2a · From independent opening meters to the size of the effect

Regress the three opening means on $x$ with an intercept.
Given the loads, the three rows of the estimated $G$ have
independent Gaussian errors of covariance $3(X^\top X)^{-1}$,
where $X$ stacks the centred predictions. For $g=\mathrm{tr}(G)/3$
the standard error is $\sqrt{\mathrm{tr}((X^\top X)^{-1})/3}$.
Use $\|G\|_F^2\ge3g^2$ and subtract five standard errors
from the absolute estimate with floor zero. The second bound
uses the nine-dimensional whitened error ball at the same tail
probability $2\Pr(N(0,1)>5)$. Its Euclidean radius in matrix
units is at most $\sqrt{3\chi^2_{9,1-p}}/\sigma_{\min}(X)$.
Subtract that radius from the estimated Frobenius norm before
applying the identity.

| L3 start | Identity prediction | Measured $g$ | Trace floor | Matrix floor |
|---|---:|---:|---:|---:|
| 1573001 | 0.14030 | 0.968 ± 0.076 | 0.04812 | 0.01217 |
| 1573002 | 0.06233 | 1.114 ± 0.319 | 0 | 0 |
| 1573003 | 0.16852 | 1.036 ± 0.050 | 0.10367 | 0.06608 |

The smaller residual tails are 0.339, 0.394 and 0.362.
An independent rotation of meter axes preserves the matrix bound
while it can change the trace. Replacing the response by a
unit vector in the same direction at every close erases the
contrast. That control illustrates why response linearity
matters. Nothing here identifies the size of a physical ball.
