# A complete tree sweep always changes a sharp colour signal

**2a · Observer measurements.** Prepare a single colour marker at one
holder of a uniform background. After release compare two stops on matched
launches, first after any history of turns, then after each edge has been
visited exactly once more. Whatever the order of that sweep, at least one
terminal comparison changes by a bounded amount. The signal also retains
spatial contrast at every stop.

The [fixed-order proof](../../research/registered_persistence/README.md)
already gives an exact answer when the same sweep repeats. For a marker
launched at degree $d_v$, the odd comparison one period apart is
$(1-2^{-d_v})/2$. Here the next order can differ from the previous one.
For example, on the [Level 1 guide](SCOPE.md), observer 0 launches and
the first two turns are 16–12 then 0–16. The comparison from there is
$1/4$ for a repeated sweep and $3/8$ for a reversed sweep. The reversal
is a robustness control. Registered priorities still give the repeated order.

## What to compare

Match the holders' continuing local counts including waits. Each launch
ends at its chosen stop with no intermediate read. Use a fixed background
colour and a distinct marker colour, with aligned local axes in that pair.
The [three-holder readout](local.py) extends to $n$ holders using
$2+\lceil\log_2 n\rceil$ settings.

* Read all positions in Z. Exactly one holder should report the marker.
  Count missing or multiple reports as failures.
* On fresh launches all read X. For each bit of the holder indices
  $0,\ldots,n-1$, use another launch ensemble with X for zero and Y for one.
  Compare the signed answers. Each pair has a differing bit.

Form the comparison matrix $R$ with the position probabilities on the
diagonal and $R_{ij}=(\langle X_iX_j\rangle-i\langle X_iY_j\rangle)/2$.
If the available setting has Y first, reverse the imaginary sign. This
identity follows by restricting the local sign products to the one-marker
sector. With $e=\mathbf1/\sqrt n$ and $Q=I-ee^\dagger$, compare
$z=QRe$ at the two stops. This uses only reported probabilities. It
requires neither a joint measurement between launches nor a phase
reference between stops.

**1 · Substrate and hypotheses.** Take a finite connected tree on $n\ge2$
holders in the closed colour sector with fixed exterior and equal charges.
The electric phase is common and drops out of every comparison. Let $d$
be maximum degree and $\lambda$ the first positive eigenvalue of the
unweighted graph Laplacian. For any matched history and following complete
sweep, the prediction is

$$
\|z'-z\|\ \ge\ c=
\frac{\lambda\sqrt{n-1}}{n\sqrt{d^2+\lambda^2/4}}>0.
$$

Thus the usual odd comparison $(1-\mathrm{tr}(RR'))/2$ is at least
$c^2/2$, since the squared operator norm of a difference of two rank-one
unit-trace projectors is $1-\mathrm{tr}(RR')$. At equal stops it vanishes.
This lower bound allows for changed orders and can be much smaller than
the repeated-order answer.

## Why cancellation cannot freeze the reading

In the calculation write $R=xx^\dagger$ for normalized marker amplitudes.
On an oriented edge with difference column $b$, the registered turn
$(I+iS)/(1+i)$ for the endpoint swap $S$ subtracts $bf$ with
$f=(1+i)b^T x_{\rm pre}/2$. Every turn fixes $e$. Thus the sharp
launch gives $e^\dagger x=1/\sqrt n$ throughout in this phase convention,
$\|Qx\|^2=1-1/n$, and $z'-z=(x'-x)/\sqrt n$. At every stop the sum of
the adjacent odd readings $b^T R b/2$ is at least
$\lambda(1-1/n)/2$ by the Laplacian bound.

Put the edge columns of $B$ in visit order and collect their pre-visit
$f$ values. Disjoint contacts can be listed in either order. With $L$
the strictly lower part of $B^T B$, the start and end obey

$$
x'-x=-Bf,\qquad B^T x=Gf,\qquad G=(1-i)I+L.
$$

Indeed, each pre-visit difference subtracts the contributions of just the
earlier edges. A tree makes $B$ injective with smallest singular value
$\sqrt\lambda$. Each edge meets at most $2d-2$ others. Row and column
sums in absolute value give $\|G\|\le\sqrt2+2d-2$. These facts alone
give the displayed bound with the denominator's square root replaced by
$\sqrt2+2d-2$.

For the stronger bound let $B^+=(B^T B)^{-1}B^T$. On $e^\perp$ the inverse
of $I-U=B G^{-1} B^T$ for this sweep $U$ is
$K=(B^+)^T G B^+$. Since $G+G^\dagger=B^T B$, its Hermitian part is
$Q/2$. The skew part of $G$ is $-iI+(L-L^T)/2$ with norm at most $d$
by the same edge count. Hence the skew part of $K$ has norm at most
$d/\lambda$. Adding a scalar half identity to a skew-Hermitian operator
gives $\|K\|\le\sqrt{1/4+(d/\lambda)^2}$. Apply this to
$Qx=K(x-x')$ to obtain $c$.

For scale, $\lambda\ge2-2\cos(\pi/n)\ge4/n^2$. Sort a real minimizing
vector. Each adjacent gap is crossed by some tree edge and each squared
edge difference pays at least the sum of squared gaps it crosses.
The sorted path has the same norm and mean, and the path spectrum gives
the first inequality. For bounded degree this guarantees at least a
constant times $n^{-5/2}$ in the change of $z$. Typical motion can be larger.

## Resolution, controls and limits

If each complete terminal distribution has total variation error at most
$\epsilon$, each diagonal error is at most $\epsilon$ and each complex
off-diagonal error at most $\sqrt2\epsilon$. The Frobenius bound gives
error at most $2\sqrt{n(2n-1)}\epsilon$ on the change. A threshold $c/2$
separates ideal motion from a frozen signal if
$\epsilon<c/(4\sqrt{n(2n-1)})$.

| Follow-up on release 20261203-electric-seams-v1, seed 2026120113 | Settings | $c$ | Sufficient error ceiling (rounded down) |
| --- | ---: | ---: | ---: |
| [Level 1, 0–16–12](local.json) | 4 | 0.22866 | 0.01476 |
| [Level 4, 288–291–290–481–483–480](../row_26/pair_ruler.json) | 5 | 0.04982 | 0.00153 |

The [checks](test_tree_motion.py) reuse the Level 1 terminal records
through count 1026 and the Level 4 impulse comparisons through count 8,
test every ordered choice of background and marker in the full three-colour
space, and check the inverse on paths through six holders and two branching
trees for every edge order. Level 4 uses turns 291–290 and 481–483,
then 288–291, 290–481 and 483–480. The respective manifest SHA-256 values
are `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`
and `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
These are simulated follow-ups on archived wiring.

Freezing the turns gives zero change. A uniform coherent input stays
fixed with zero spatial contrast. The uniform incoherent mixture stays
fixed with positive spatial contrast and fails the equal-stop purity
check. The theorem requires matched orders across the repeated launches.
Averaging over hidden schedules can cancel changes. It also requires the
sharp preparation, equal-charge turns, a tree and one visit per edge in
the comparison window.

**2b · Limit.** The records establish persistent coherent change for this
signal. They do not establish a trajectory, a speed in spacetime or
binding of a multi-defect object. The [private-answer proof](SCOPE.md)
is a separate check on the same guide.

From the research repository root run

    python -B -W error -m pytest -q -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/row_04/test_tree_motion.py
