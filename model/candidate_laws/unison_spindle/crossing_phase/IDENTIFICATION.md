# Two detectors identify the opening on one reciprocal exchange

## 2a · Observer measurements

Use Spindle [L2-7093](../CHARGED_FLIGHT.md), active write 3.
Homes 198 and 204 exchange hands. Both read in the even basis.
Both hands start at reset. Observers 0 and 319 receive the
record. The second apparatus would switch both homes to the odd
basis. The preparation, contacts, reset and total rotation stay
fixed. This is a result about the conditional probabilities
on a published setting. The two signs in that archive alone
cannot estimate four probabilities.

Let $p_{ij}$ be the plus probability on the journey from
$i$ to $j$ and let $q_{ij}$ denote its value with the
switched detector. Define the single observable contrast

$$
 G=p_{198,204}+q_{198,204}-p_{204,198}-q_{204,198}.
$$

Use the [four locations](METHOD.md) for the turning hand.
Require the same nonnegative split on both legs with
$A+B+D+C=t=\pi/6$ and $H=(3+\sqrt5)t/2$. Let a star denote
the ordinary opening $(t,0,0,0)$. There are two results.

1. With the original detectors, even exact probabilities allow
   a common timing with $B+D=t/2$. The new detector changes
   the two alternative predictions relative to the ordinary
   predictions by about $+0.01735$ and $-0.00270$ respectively.
2. With both detectors, **every** timing in this simplex satisfies

$$
 G-G_* \ \ge\ (B+D+C)/40 .
$$

This extends by integration to **any mixture** of splits common
to both directions and both detector settings. Exact agreement
on the four probabilities forces the entire turn to occur at
opening almost surely. An upper bound $\delta$ on the excess
bounds the mean turn away from the opening by $40\delta$.
The bound applies even if the mixture on this exchange differs
from that on every other exchange.

### Proof on the recorded inputs

The [certificate](interval.py) uses 192-bit balls and treats the
delivered binary64 contrasts as differences of exact binary
inputs. Rebuild the port matrices by the [algebraic formula](../rank.py)
and propagate the [loop force](../../unison_loom/exchange_calibration.py)
through the preceding two reports. The first claim uses the
[inward map](METHOD.md) on a square of radius $10^{-8}$ about
$(0.1490272706977,0.2282983019212)$ in the coordinates
$(A,B)$ with $D=t/2-B$ and $C=t/2-A$. In this check the
interval Jacobian over the entire square bounds the variation.
The inverse of the centre Jacobian exists. Both components
of the preconditioned map lie strictly inside the square.
The reported changes use the whole square.

For the second claim write $(B,D,C)=s u$ with $u$ on the
unit two-simplex and $0\le s\le t$. Interpolate
$Q(s,u)=(G-G_*)/s$, using the directional derivative at zero.
At all 325 angular nodes of denominator 24 and all 11 radial
nodes $kt/10$, including zero, the lower endpoint exceeds
$0.035$. The following bounds control every gap.

Each variable turn on five modes has a projection as generator.
The total high phase is fixed. Remove an overall phase from each
low turn so its generator has norm $1/2$. A mixed derivative of
order $k$ of a probability then has magnitude at most one by
the product rule on the amplitude and its conjugate. For radial
motion the sum of absolute angle slopes is two. Thus the third
radial derivative of $G$ is bounded by $4\cdot 2^3=32$.
The representation of $Q$ as the average of the first derivative
on the ray bounds its second radial derivative by $32/3$.
Linear interpolation on the ten radial intervals costs at most
$32t^2/(24\cdot10^2)$.

At fixed $s$ hold $A=t-s$ fixed when extending $u$ off its
simplex. Each angular second partial of $Q$ has magnitude at
most $4s$. Round the cumulative coordinates of $24u$ down
after adding the same uniform number in $[0,1)$, then difference
adjacent rounded values, starting from zero. The resulting
counts sum to 24 and each rounds its own input up or down
without bias. Each scaled error has second moment at most
$1/(4\cdot24^2)$. The expected squared sum of absolute errors
is at most nine times that bound. The first Taylor term cancels.
The angular allowance is at most $36t/(8\cdot24^2)$.
Subtracting both allowances leaves more than $1/40$.

## 2b · Shared events

The two original conditional probabilities cannot separate
these timings. The extra comparison can do so on this setting,
in this chart, with the stated total and with the timing held
fixed under detector changes. This exact result concerns a
choice of observable. Repeating the same shot with a new seed
generally changes its settings. The [large experiment](README.md)
therefore tests its own forecasts across the actual settings.
Neither a flight duration nor an independent clock rate has
been supplied by this proof. The final law is open.
