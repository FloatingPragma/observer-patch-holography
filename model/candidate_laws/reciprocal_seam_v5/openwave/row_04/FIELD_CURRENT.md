# Which way does the charge contrast move?

**2a · OW-04.** Reversing a launch phase reverses the **net transfer**
across the chosen link on 13 of 17 branches. On four others it changes
the amount while both transfers go outward. On **all 17** the part of
the displacement that changes sign points along the chosen edge in each
of the 28 World views, in the sense of positive projection.

[Opening and charge records](FIELD_SITES.md) · [Simulated counts](field_forecast.json) ·
[Preparation and precision](FIELD_FORECAST.md) · [Checks](test_field_current.py)

## Read the transfer without estimating a speed

Use the same [v5 Level 202](../../cloud/receipts/level202-r13952/manifest.json)
paths and matched releases. Let $i$ be the original home and $j$ its
chosen neighbour. The two supplied launches have **identical** position
rates $(4/5,1/5)$ and relative phase $+\pi/2$ or $-\pi/2$, including
the changed electric link. Ask both launch homes at their last active
visit in the first list, on fresh copies, whether they have the distinct
charge. Include every
trial. Use the simultaneous .005 per-rate allowance of the forecast,
with failure probability below .008 under its sampling assumptions.

Cut the path on paper at $ij$. Let $P_\pm$ be the probability on
$j$'s side at that stop. The net transfer of the tag is $I_\pm=P_\pm-1/5$.
Multiply by tag minus background charge to obtain signed charge entering
that side. If $j$ is a leaf, use its frequency directly. If $i$ is a
leaf, use one minus its frequency. Examples before the error allowance:

| Launch edge | Local visits $i,j$ | Charge contrast in thirds | $I_+$ | $I_-$ |
|---|---|---:|---:|---:|
| 1573534092 → 1573534086 | 2,1 | +4 | .69756 | −.09866 |
| 1576626790 → 1576626791 | 2,1 | −3 | .69969 | −.09977 |
| 1512738930 → 1512738942 | 1,2 | +1 | .54758 | .15369 |

On the five-home path, $j$ meets its outer neighbour only **after**
meeting $i$. That outer home starts with no tag. Thus $p_{j,\pm}=rP_\pm$
for a common unknown retention $r$. Since $P_+\le 1-p_{i,+}$,

$$
P_+\ge p_{j,+},\qquad
P_-\le p_{j,-}(1-p_{i,+})/p_{j,+}.
$$

With errors against the conclusions, $I_+>.047$ everywhere and
$I_-<-.004$ on the 13 reversing branches, covering contrasts
$-3,1,3,4$. On cases 0, 3, 5 and 9, $I_->.14$.

## 2b · A directed first moment

Write $d_h=(p_{h,+}-p_{h,-})/2$. Even allowing the errors,
$d_j>.096$ and $d_i<-.191$ on every branch. Until the one visit to
$ij$ the two alternatives occupy disjoint sides. Their relative phase
first affects probabilities at this visit, giving equal and opposite
changes at its ends. Remove all edges already visited. Each surviving
component at an end can receive amplitude from that end alone, since
any earlier departure would have to reuse a tree edge to get back.
Later turns therefore distribute each change in nonnegative proportions.
Every $d_h$ on $j$'s side is nonnegative and every one on $i$'s side
nonpositive. Thus $(I_+-I_-)/2\ge -d_i>.191$.

For chart positions $X_h$ and $e=X_j-X_i$, the [test](test_field_current.py)
checks $(X_h-X_i)\cdot e\ge0$ on $j$'s side and $\le0$ on $i$'s
in each chart. Receiver changes translate all points. Consequently

$$
\frac{e\cdot\sum_h d_h(X_h-X_i)}{e\cdot e}\ge d_j>.096 .
$$

This uses the tree order, a coordinate projection and two local frequencies per setting.
It needs no physical norm or fitted terminal transfer coefficient.

## What a launch momentum could mean here

With the registered turn convention the eight early frequencies
[recover](FIELD_FORECAST.md) $y=2\Im(\bar u v)$ for launch amplitudes
$u,v$ at $i,j$. The inverse row sum is below 8.85. With the .005
allowance the two inferred signs satisfy $y_+>.75$ and $y_-<-.75$.
For the edge exchange price $H(s)=g|u-e^{is}v|^2$, $g=\pi/4$,

$$
H'(0)=\tfrac12[H(\pi/2)-H(-\pi/2)]=g y .
$$

A phase slope with $s=k\cdot e$ therefore has price gradient $g y e$,
ideally $\pm(\pi/5)e$. This is a finite launch comparison. Other
contacts can precede this edge. A launch copy resolving location erases
the gradient, and the equal mixture of opposite phases gives zero.
Conjugating both transfer and preparation flips the inferred phase
convention while preserving each position rate. The measured direction
for a **named** pair of settings survives. No conserved momentum,
physical momentum unit, free-space speed or third independent direction
follows.

Replay from the repository root with
`python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs model.candidate_laws.reciprocal_seam_v5.openwave.row_04.test_field_current`.
