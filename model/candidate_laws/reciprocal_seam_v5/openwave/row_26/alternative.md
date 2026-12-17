# The same radial records admit different oblique echoes

**OW-26 and OW-27 · 2b.** Use the [two World lines](ruler.py)
in Level 202 v5 job `20261216-v5-r13952-02`, shot 0. On the
$+i/2$ launch, $α=.9$. The [clock and tagged return records](ruler.json)
test squared relative rate $1-α/j$ and equal increments of prompt
return time at contact indices $j$. These are separate simulated
banks. The [exclusion](logconvex.md) needs a relation between the
radial and clock coefficients. Here is what remains possible without it.

## An explicit band

On $1≤x≤6$ write a static spherical metric
$$
 ds²=-F(a)dt²+da²/B(a)+a²dΩ².
$$
Two assignments give $F(a(x))=1-α/x$ and constant radial light time
per unit $x$. Neither uses a measured area.

* Keep $a=x$ and the Schwarzschild lapse $F=1-α/a$, but put
  $B=k/F$ for any constant $k>0$. Then $dt/dx=1/√k$ radially.
* Keep $B=F$ and put $a=x-α\log x$. Then $da/dx=F$ and $dt/dx=1$.

Selecting a common time gain per assignment matches the increments.
The unobserved interior below station 1 contributes a common offset.
The first construction also works across the two launch signs on
the same radii and with the same $k$ **if both coefficients can change**.
This is a band model, with no vacuum equation or regular centre inferred.

More generally on an increasing branch, for $y=F/A$ and measured radial
time derivative $dT/da=C/√{FB}$, one has $dT/dy=1/(yv²)$ with
$v²=F'(a)√{B/F}/C$. The [four-station test](test_logconvex.py)
rules out every positive concave $v(y)$ on that branch. For the first
assignment with $A=1$, $v$ is proportional to $(1-y)/√y$, strictly convex.

## A distinguishing measurement, still proposed

At station 1 compare radial and oblique rays sent to a returning mirror
on shell $j=2$ or 3. Use the same outward angle $ψ$ in the sender's
local orthonormal frame for both shells. Require matched retroreflection,
a common clock gain and angle-independent delay within each shell.
Subtract the radial round trip from the oblique one to give $Δ_j$.
No synchronization across stations enters.

For a null geodesic the angular momentum divided by energy is
$ℓ=a(1)\sin ψ/√{F(a(1))}$. The travel-time integrand acquires the
factor $(1-ℓ² F/a²)^{-1/2}$. Thus as $ψ$ tends to zero
$$
 \frac{Δ_3}{Δ_2}\longrightarrow \frac{I_3}{I_2},\quad
 I_j=\int_1^j\frac{F(a(x))}{a(x)^2}\,dx
 =\begin{cases}
  1-1/j-(α/2)(1-1/j²) & a=x,\\
  1-1/a(j) & B=F\text{ above}.
 \end{cases}
$$
The limits are **1.64103 and 1.83943**. At $\sin ψ=1/20$ one has
$0≤u=ℓ²F/a²≤1/40$. The excess factor $(1-u)^{-1/2}-1$ lies
between $u/2$ and $(40/39)^{3/2}u/2$ by differentiation. This already
separates the predicted ratios, **below 1.71 versus above 1.77**,
before any timing errors. [Independent integration](test_alternative.py)
gives 1.64033 and 1.83863. The present one-dimensional prompt records
supply neither this angle and mirror comparison nor a reason to identify
their signals with metric light.

## Angular and timing tolerances

The exact angle need not be known if one collimator repeats a fixed
nonzero launch with $s=\sin ψ≤.08$. More generally write $s_j$ for
the two launches. Since $a≥1$ and $F≤.7$, both models have
$u≤U=7\max_j s_j^2$. Relative to $u/2$ the exact excess factor lies
between 1 and $b=2/[\sqrt{1-U}(1+\sqrt{1-U})]$. Thus the observed
ratio lies within a factor
$$
b\,\frac{1+e}{1-e}\max\{s_2/s_3,s_3/s_2\}^2
$$
of $I_3/I_2$ if each **subtracted excess** has relative error at most
$e$. For the common launch, $e=.01$ gives **below 1.733 versus above
1.742**. For independent aim errors within .0005 radians of
$\arcsin(.05)$, both sines lie in $[.0495,.0505]$. With $e=.001$
the bounds are **below 1.735 versus above 1.740**. These precision
requirements apply after removing delay. Neither is a percentage of
the full flight time.

Matching matters. Holding $s_2=.05$ in the first model and varying
$s_3$ continuously from .05 to .055 crosses the second model's
prediction at equal sines .05. Unknown independent aims can therefore
hide the difference even with perfect timing.
