# A neutral body with positive translation mobility and zero electric stiffness

**Moving all four stocks and displacing their charges give different results.** On the homogeneous honeycomb there is a coherent, mobile, predominantly connected band. In this band an impulse on the centre leaves a nonzero mean velocity. A uniform vector potential has zero static energy curvature, even though a sudden electric impulse has positive work curvature. Keeping just that sudden curvature in a calculation of static attraction would give a spurious coupling.

[Reconstruction](band.py) · [Readings](readings.json) · [Independent checks](test_band.py) · [Lean bounds](Mobility.lean) · [Earlier angular preparation](../../../../operational_coarea/star_transport/README.md) · [Retarded release](../../ASYMPTOTIC.md) · [Two-station comparison](../DESIGN.md)

## The comparison and its scope

Use the [material exposure](../../../../operational_coarea/star_transport/README.md#what-the-observers-compare) with all contacts active on the regular honeycomb. The field carries sharp integer strings, updated on every exchange. The cost is
$$
 H=\sum_{ab}\left[(1-S_{ab})/2+8(n_a-n_b)^2\right]+\sum_e E_e^2/18 .
$$
Here $n$ is occupancy among vacancies and $S$ is the [booked full exchange](../../../../../../electric.py). Choose one lower and three distinct colours in the **symmetric** sum of their orders. Each colour has charge $+1$, the lower $-3$. Exchanging two colours is quiet. This choice gives the same sign on every hop. The earlier antisymmetric colour singlet has a different Hamiltonian. The electric gain, translation-invariant chart, preparation and common exchange hand are supplied. This is a commissioned material comparison with the propagating field step parked. It is distinct from the c5 vacuum drive and from a claim about a physical particle.

On repeated preparations the stations pool the four charged positions. Measure $X=\sum_i x_i/4$ in face pitches and $D=\sum_i q_i x_i$ in charge thirds times pitches. Obtain velocities from position differences at neighbouring exposures, or from the signed exchange current. A phase gradient on $X$ shares the applied wave number equally among all four holdings. A gradient on $D$ phases each holding by its charge. Count all outcomes. The clocks below measure material exposure. No chart coordinate is identified with a proper radius.

## Isolation of a moving band on the full graph

Start with a lower at a vertex and colours on its three neighbours. The canonical field has flux $-1$ from centre to each leaf. Keep the connected component under **all** allowed exchanges from this opening, including disconnected configurations, lower-colour interchanges and arbitrary reachable electric strings. Divide out Bravais translations for the internal coordinate. There is no stabilizer of a configuration under a nonzero translation because the lower has a definite address. Write a Bloch wave as $e^{ip\cdot X}$ times an amplitude on this quotient. Each directed hop from row $i$ to column $j$ multiplies the original matrix element $-1/2$ by $e^{ip\cdot\Delta X}$, using the actual unwrapped displacement. Individual increments are bounded.

**Paths that translate.** For neighbouring centres $A,B$ write $C,D$ for the other neighbours of $A$ and $U,V$ for the other neighbours of $B$. Use the seven contacts
$$
 BU,\quad AB,\quad CA,\quad BV,\quad AB,\quad DA,\quad BV .
$$
They carry the canonical star at $A$ to the canonical star at $B$, **including its electric strings**. These are possible paths of the unrestricted generator. No steps are selected in the release. The [replay](band.py) applies the native swaps in both sublattices, all three directions and both orders of each outer pair. Two such paths with distinct bonds return to the same quotient configuration with displacement one pitch and zero dipole change. Their displacements span the plane. Thus the component is translation invariant. Rotation by $120^\circ$ preserves it too.

**Why the bottom in the zero-momentum sector is isolated.** The string diagonal is unbounded, with a bounded hopping term of uniformly finite degree. Use the lower at each of the four positions of the same star, carrying the string changes of the internal swaps. Centre amplitude 1 and leaf amplitudes $4/5$ give trial energy $51+35/73$. The six vacant exits contribute 51, the internal star Laplacian contributes $3(1-4/5)^2/2$ before normalization and the four squared string lengths are $3,11,11,11$.

To bound the escaping configurations, discard a finite set of quotient vertices. Discard connected supports with string magnitudes at most 3 and all nonzero edges within 16 steps of the support. On the remaining connected configurations the squared string norm is at least the following lower bounds **plus six**.

| Support | Lower position | Basic lower bound |
|---|---|---:|
| Star | centre | 3 |
| Star | leaf | 7 |
| Path | endpoint | 8 |
| Path | internal | 6 |

Indeed an integer Gauss flow decomposes into three unit paths to the lower and directed cycles. Its squared norm bounds their length and costs at least two extra for a repeated edge. The shortest path length sums are $3,5,6,4$ respectively. Except at the star centre two of the shortest paths necessarily share the final edge, by uniqueness at distances one and two. A longer route costs at least two more on this bipartite lattice. A magnitude at least four alone costs at least 16. Otherwise, if the total squared norm is below 16 a component reaching farther than 16 from the stocks must be disjoint and carry a cycle of length at least six. The same lower bound 3 holds for arbitrary disconnected holdings.

After removing the common $51+6/18$, the star form on centre and collective leaf norms has diagonal lower bounds $3/2+3/18,1/2+7/18$ and off-diagonal magnitude at most $\sqrt3/2$. The path form on endpoint and internal norms has diagonals at least $1/2+8/18,1/2+6/18$ and off-diagonal magnitude at most $1/2$. Drop the positive middle-edge Laplacian. These estimates follow by Cauchy–Schwarz on the internal swap matchings and still hold for a principal restriction. They give $8/25$ and $77/200$ lower bounds.

Use the [exit census](../../../../operational_coarea/star_transport/GROUND.md#a-gap-for-other-internal-modes-in-a-uniform-medium). A connected support has six exits. A departure from a star has one connected parent, a departure from a path at most two, and the two sets are disjoint. Every inverse exchange restores a unique incoming string. For respective star, path and disconnected norms $s,p,q$ the coupling out has norm $z$ satisfying $z^2\le3s^2/2+3p^2$. Every disconnected support has at least eight mismatched edges. Therefore outside the finite set,
$$
 \langle H\rangle\ge
 (51+1/3+8/25)s^2+(51+1/3+77/200)p^2+
 (64+1/6)q^2-2qz\ \ge\ 51.481
$$
for unit norm. [Lean](Mobility.lean) checks the scalar estimates. The trial lies lower. The variational principle therefore places the bottom at an isolated eigenvalue of finite multiplicity. This argument does not give its gap to the next discrete line.

At zero momentum replacing amplitudes by their moduli can only lower energy. The eigenvalue equation propagates strict positivity along every edge. Equality then requires a common phase, so the ground line is simple. Denote its normalized positive amplitudes by $\psi_i$. Bounded analytic changes of the hopping phases preserve an isolated simple line near zero. Projecting its zero-momentum equation onto disconnected configurations gives
$$
 (64+1/6-51-35/73)^2 q^2\le3(1-q^2).
$$
Thus the probability of connected occupancy exceeds **98.17%**. This is a reading at any chosen exposure in that line, also approached by narrow momentum packets. It allows disconnected alternatives throughout the coherent evolution.

## From recoil to force

For any directed hop increment $s_e$ choose the hopping phase $e^{iks_e}$. Let $J=H'(0)$ be its current, $T=H''(0)$ its quadratic or seagull term, and $\mu$ the spectral measure of $J\psi$ at excitation energy $\Delta$ above the bottom. This vector is orthogonal to $\psi$ by reality. Two equivalent expressions for the relaxed energy curvature are
$$
 \mathcal K=\langle T\rangle-2\int\frac{d\mu}{\Delta}
 =\min_\phi\sum_{e=ij}\psi_i\psi_j(s_e+\phi_j-\phi_i)^2 .
$$
Count each edge once, retaining parallel edges. The first equality comes from differentiating the isolated eigenvalue equation on its orthogonal complement. For the second, the first derivative of the normalized eigenvector can be taken purely imaginary, $i\psi_i\phi_i$. Substituting phased amplitudes in the Rayleigh form and differentiating twice gives the displayed sum. Real amplitude changes at second order drop out by stationarity. Equivalently the usual second variation is minimized at this first eigenvector derivative. The argument extends from finite-support variations by the quadratic form norm, since the diagonal is unchanged and the degree and hop increments are bounded.

For $s_e=u\cdot\Delta X$ in any nonzero direction $u$, pick one of the two-bond translation cycles with displacement $a$ and $u\cdot a\ne0$. The phase corrections telescope. Cauchy–Schwarz bounds the sum below by $(u\cdot a)^2/\sum_e n_e^2/(\psi_i\psi_j)$ using the finite signed multiplicities $n_e$ of that cycle. This is strictly positive. Threefold symmetry makes the tensor isotropic. Thus a **finite positive translation inertia** $1/\mathcal K_X$ exists in face-pitch and exposure units for a unit direction. No claim of a numerical value on the full graph is needed.

This curvature has an operational velocity test. Apply a small impulsive phase $e^{ik u\cdot X}$ to the lowest zero-momentum preparation and read the mean current at exposure $t$. The velocity derivative at zero kick is
$$
 L(t)=\langle T\rangle-2\int (1-\cos(\Delta t))\,d\mu/\Delta .
$$
In the shifted representation evolve the original vector with $H(k)$ and read $H'(k)$. The direct variation of the meter gives $\langle T\rangle$, and integrating the two orders of the current correlation gives the cosine term. If instead a uniform mechanical force acts through work $-g u\cdot X$, first variation superposes those impulses. For any observation time $t>0$ and spectral gap $\delta>0$,
$$
 \left|\frac{\partial_g\langle V(t)\rangle|_0}{t}-\mathcal K_X\right|
 =\left|\frac1t\int_0^t L(s)\,ds-\mathcal K_X\right|
 \le\frac{\langle T\rangle-\mathcal K_X}{t\delta}.
$$
Equivalently apply the phase at constant rate and take the derivative before the time limit. The zero-momentum formula describes a broad wave packet with momentum width taken to zero at fixed time first. The scalar work slope here is a **calibration force**. Deriving an interaction with that slope from the remote source remains essential.

## Does the body retain the electromagnetic quadratic coupling?

For $s_e=u\cdot\Delta D$ the answer at zero frequency is exactly **no**. Neutrality makes $D$ independent of the translated origin, so the entire uniform phase is removed by a diagonal unitary *within each momentum sector*. The total spectrum is unchanged. In contrast the fixed-state curvature $\langle T\rangle=\sum_e\psi_i\psi_j s_e^2$ is positive since charged exits have positive weight. The current term cancels it exactly. A slow uniform electric twist and an impulse on the centre test independent properties.

This cancellation has a direct counterpart for the registered electric and magnetic comparisons. On a planar patch with finitely supported electric strings the Gauss relation gives $D=-\sum_{ab} E_{ab}(x_b-x_a)$. On a regular periodic chart use the oriented bond vectors, including the local vectors across a seam, in that last expression. Each swap changes it by precisely its charge displacement. Free c2 circulation adds zero because the bond vectors sum to zero around a face. The same linear functional commutes with the free c4 factors. Thus uniform static phases conjugate the complete sequence, including longitudinal prices that are diagonal in the charges or fluxes. For a Bloch sector with a compact neutral object no unbounded centre displacement is hidden in the charge phase. This argument does not discard the longitudinal electric interaction or equate a nonuniform field with a uniform phase.

On the isolated material band its current response at imaginary frequency is
$$
 \mathcal K_D(i\nu)=\langle T\rangle-
 2\int\frac{\Delta\,d\mu}{\Delta^2+\nu^2}
 =2\int\frac{\nu^2\,d\mu}{\Delta(\Delta^2+\nu^2)}
 \le \langle T\rangle\,\frac{\nu^2}{\delta^2+\nu^2}.
$$
The first expression follows by integrating the connected correlation $e^{-\Delta|t|}$ against $e^{i\nu t}$. The bound uses the static cancellation. It leaves a nonzero response at finite frequency. In a dispersion calculation with characteristic frequencies near $c/R$, the bare quadratic coefficient can matter at separations short on an internal transition scale. Extrapolating it as a constant electric Drude weight to arbitrarily large $R$ fails for this mobile band. The identity alone does not compute a two-body potential. A finite-wave-number response, the longitudinal dynamics and a correspondence between the exchange and field clocks still matter. A gap uniform on including the propagating c5 field has not been proved. The [retarded experiment](../../ASYMPTOTIC.md) instead differentiates the initial acceleration with respect to a source rate. It keeps a specified time window and preparation.

## Finite diagnostic and controls

Keep the 104 distinct internal configurations on the 24 seven-hop paths. Include every native edge among them and retain the full incident diagonal. This principal restriction has 162 edges. It tests the calculation in a small system. Its numerical values carry **no truncation bound** for the full band proved above.

| Per axis | Sudden work curvature | Static curvature | At $i\nu$, $\nu=0.01$ |
|---|---:|---:|---:|
| Centre | 0.001431840 | $1.254568\,10^{-7}$ | $1.259798\,10^{-7}$ |
| Charge | 2.231380125 | 0 | 0.000535762 |

The [replay](band.py) computes the weighted phase minimum and the current spectral sum separately. Adding one extraneous phase on a cycle edge changes the static charge result to $3.875\,10^{-8}$ along that test axis. The [tests](test_band.py) recover the centroid mobility from velocities at opposite wave numbers, keep those velocities under an added charge twist and propagate the kicked current at three finite exposures. This is a comparison of simulated ensemble means on the translation quotient. Selection of the symmetric colour ground packet and suppression of all unwanted lines are preparation assumptions. The same carrier can therefore have a positive mechanical recoil and a vanishing static electric coupling at zero wave number. A source-generated force on this carrier remains open.

Run from RER with NumPy and the Lean environment.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.dispersion.recoil
d=model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/retarded/dispersion/recoil
python3 -B -W error -m "$m.band" --verify
python3 -B -W error -m pytest -q -p no:cacheprovider "$d"
f="$PWD/$d/Mobility.lean"
(cd Lean && lake env lean -j2 -DwarningAsError=true "$f")
~~~
