# Can local wave returns measure proper area without a lapse map?

**Yes, conditionally.** Sum the signed return of one normalized scalar probe in
each independently identified cell. Use the same filter width on local proper
clocks. With the resolution assumptions below, the first two coefficients
measure proper volume and boundary area. A fixed finite guide can miss both.

[Slab checks](test_proper_trace.py) · [Light crossing alternative](rim_balance.md) · [Two source settings](matched_sources.md)

## 2a · What observers would record

For each of GHI and BFA use fresh copies at the matched release settings of
[the source experiment](matched_sources.json). Identify both regions on a
common static rest section, each with the boundary used in its entropy
comparison. Resolve a single real scalar field propagating at calibrated
unit local speed. In the effective
metric \(-N^2dt^2+h\) let \(o=h/N^2\) be optical space. Assume a smooth compact
three-dimensional section, smooth boundary, smooth positive lapse bounded
away from zero, and free wave equation \(\partial_t^2 u+L u=0\) with L the
nonnegative optical Laplacian. Begin with a Dirichlet wall. A second run
with a Neumann wall is optional. The wall must leave the geometry unchanged.

Prepare a unit cell profile e with zero initial velocity. At proper delay τ
read its **signed overlap** with the returned field, including misses. For
the clock at x this is \(\langle e,\cos(\tau\sqrt L/N(x))e\rangle\).
Normalize against the same local preparation at zero delay. Average with
density \(e^{-\tau^2/(4s)}/\sqrt{\pi s}\) on τ ≥ 0. The Gaussian cosine
transform gives \(\langle e,e^{-sL/N(x)^2}e\rangle\). Squaring the response
first changes the filter. Different cells can run on separate trials with
unrelated clock origins. Within one cell, launch the whole profile on one
static time slice and collect its overlap on another. Include any mismatch
in the summed error budget under refinement.

Observers must independently match proper duration units. If the clock
used for a cell reads g times proper duration and the filter uses those
raw readings, its effective heat time is \(s/(gN)^2\). A common constant g
rescales the inferred volume by \(g^3\) and area by \(g^2\). Even stable
rates that vary across the region can bias comparisons of changes.

Cover the region once by disjoint cells C. For optical measure μ take
\(e_C=1_C/\sqrt{\mu(C)}\) in the wave inner product, clock \(x_C\in C\).
At each fixed s > 0, sum the cell averages and refine the maximum diameter to zero.
Indeed a term is the integral of the heat kernel over C × C divided by μ(C).
Uniform continuity for these positive filter times makes the sum converge to

\[
 H(s)=\int K_o(s/N(x)^2;x,x)\,dV_o(x),\qquad I(s)=(4\pi s)^{3/2}H(s).
\]

The normalization leaves **one** cell weight. A zero-delay calibration of a
matched uniform source and receiver cancels the unknown norm. Mere station
counts or bare point-return densities need extra weights. A smooth positive
density change is harmless if both kernel and detector transform by the
corresponding unitary conjugation. Missing cells, extra polarizations,
unknown wave speed or a nonuniform gain can change the inference.

## 2b · Why the two coefficients are proper

Use the [smooth boundary heat expansion, Grieser §3](https://web.math.ku.dk/grubb/notes/heat.pdf#page=16)
and [Dirichlet and Neumann signs, Eqs. 5.17–5.20](https://arxiv.org/pdf/hep-th/0306138#page=48).
In optical normal distance y, the leading reflected term on the diagonal
at heat time t is \(\mp e^{-y^2/t}\) relative to the free factor
\((4\pi t)^{-3/2}\), minus for Dirichlet. Substitution of \(t=s/N^2\) locally
therefore weights the bulk by \(N^3\). In the collar integrate
\(N^3 e^{-N^2 y^2/s}\) over y ≥ 0. Freezing N and the Jacobian at the
wall gives \(N^2\sqrt{\pi s}/2\). Their smooth variation costs O(s), as
do the next rapidly decaying collar term and the bulk correction. Thus

    I_D(s) = V − √(πs) A/2 + O(s),      I_N(s) = V + √(πs) A/2 + O(s).

The weights convert optical measures to proper ones. This calculation
uses local times inside the integral, not the spectrum of a single
globally rescaled generator. A single wall choice gives V as the limit
of I and A as the limit of \(2[I_D(s)-I_D(4s)]/\sqrt{\pi s}\).
With both walls take the mean for V and \((I_N-I_D)/\sqrt{\pi s}\) for A.

For a preparation derivative δ, require the expansion with a differentiable
O(s) remainder whose derivative is also O(s), on the matched domains. Then

    s δH_D = δV / [(4π)^(3/2) √s] − δA/(16π) + O(√s).

Only at δV=0 does the raw scaled derivative tend to −δA/(16π). Alternatively
recover the two coefficients separately before taking drive derivatives.
A finite difference at a stationary volume can retain a higher-order
volume mismatch. Even an O(d²) error in the volume slope at dial spacing
d contaminates the raw test by O(d²/√s). Require control of this ratio or
use the volume-cancelling estimators. Normalized trace errors bounded by ε
at both widths cost at most \(4ε/\sqrt{\pi s}\) in the one-wall area estimate.
Taking both limits together requires errors small compared with √s.

## A calibrated failure control

Use a unit optical interval times two unit periodic directions. Set
\(N^3=1+a f+b(1-f)\), \(f=1-6x(1-x)\). Then \(V=1+b\) and
\(A=2(1+a)^{2/3}\). The tests sum the exact local sine or cosine weights
and periodic modes, checking the finest result again at higher mode and
quadrature cutoffs. For a=.3 and b=0, A=2.382277. The paired mean gives
V=1 within 2 × 10⁻¹² on this grid.

| √s | Paired area | Dirichlet alone |
|---|---:|---:|
| 1/16 | 2.346628 | 2.273398 |
| 1/64 | 2.373394 | 2.355607 |
| 1/128 | 2.377836 | 2.368952 |

At a=b=0 the two reflected Gaussian layers give
\(\partial_a I_D=-2\sqrt{\pi s}/3+2s\) up to exponentially small terms.
Indeed each wall subtracts the integral of
\(f(y)(1-2y^2/(3s))e^{-y^2/s}\) on the half-line. The b derivative is
\(1-2s\) to that accuracy. The mode derivatives agree within 10⁻¹².

At fixed 1/√s=32, using normalized cells with 16 then 1024 subdivisions per
direction reduces the maximum absolute trace error from .387 to .000130.
With just eight per direction at 1/√s=128 both normalized readings fall below
.012 while the continuum values exceed .9. Any fixed number m of unit
probes gives \(I\le m(4\pi s)^{3/2}\). **Refine first.** No such continuum
coverage, local wave normalization or proper clock calibration on the same
v4 entropy regions has been established. The slab checks the instrument alone.
On the [nine-holder guide](nine_markers.md) a single marked colour
uses a different preparation. Counting those nine positions once cannot
give a refining cell trace. Even the [electric ports](../row_27/shared_light.md)
G3 and I8 use opposite orientations of one face difference. Counting
both as independent local scalar modes would double count that response.

~~~sh
.venv/bin/python -B -W error -m pytest -q -s -p no:cacheprovider -o consider_namespace_packages=true --pyargs model.candidate_laws.reciprocal_seam_v4.openwave.row_26.test_proper_trace
~~~
