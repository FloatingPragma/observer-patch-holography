# Weigh the neutral group before sending a signal

The four launch stations can predict the response without using any
landing or any source-to-receiver distance. First they measure how
easily the group starts moving. Then they measure how a local phase
changes two energy readings. The second comparison distinguishes two
preparations with **identical inertia and opposite predicted acceleration**.

[Design](DESIGN.md) · [Isolated scans](scans.py) · [Mean counters](scans.json) ·
[Independent tests](test_scans.py) · [Algebra in Lean](Scans.lean) ·
[Retarded kernel](../ASYMPTOTIC.md)

## The readings

At each end use a lower in the middle ring and one colour per outer
ring on the [regular chart](../ASYMPTOTIC.md#the-measured-comparison).
The outer centres are six pitches away in directions $0,120,240$ degrees.
The holders of each ring use six alternatives of equal modulus.
On each trial add successive phases $mπ/3$ around the ring. Choose
$m=±1$ independently with equal probabilities. On control copies use
$m=0,2,-2$ with weights $2/3,1/6,1/6$. The two preparations have the
same mean cosine $h=1/2$ across one side. Across two sides their mean
cosines $b$ are $-1/2$ and $+1/2$ respectively. All mean sines vanish.
Other ring positions have independent, uniform sharp probabilities.

The measurements are on isolated copies, before the field wait.
The unit-gap exchange comparison sets the exposure. Summing the six
odd probabilities gives the rim work $W$. With a phase impulse
$e^{ik\cdot x_i}$ on constituent $i$, the mean is

$$
 W_i(k)=1-\frac{hF_{1i}}6\sum_e\cos(k\cdot d_e),
$$

where $d_e$ is the owner displacement along side $e$. The six outward
links add a constant $1/2$ to the full work. Their exchanges have no
overlap with the opening. For each of three unit axes $u$ at angles
$0,60,120$ degrees, the projections $d_e\cdot u$ are zero twice
and $±1/2$ four times. Thus the [four work readings](../RECOIL.md)
give zero mean velocity and isotropic inverse inertia

$$
 1/m_i=[W_i(2πu)-W_i(0)]/8=hF_{1i}/6.
$$

Here $F_{1i}$ and $F_{2i}$ are one-hop and two-hop visibilities.
They enter the simulated apparatus. The reader uses only the counters.
The two winding preparations give the same work at **every** impulse
since only neighbouring coherences enter $W_i$.

For the translation reading put $M=\sum_i m_i$ and
$X=\sum_i(m_i/M)x_i$. Applying a single phase $e^{ik\cdot X}$
means giving constituent $i$ the wave number $k m_i/M$. This choice
has a measurable characterization. To first order, each constituent
acquires the same velocity increment $k/M$. Conversely equal increments
and a specified total wave number force exactly these shares. The
curvature of the total work in $k$ is
$\sum_i(m_i/M)^2/m_i=1/M$. This defines a translation inertia for
the prepared group. At finite distance, stopping the centroid alone
need not stop every member. The design stops each mean velocity by
its own work scan. It assumes neither binding nor persistence of this
translation over a long interval.

## The phase calibration

Choose one owner uniformly on ring $i$. On new copies apply a phase
$e^{iθ Q}$ proportional to that owner's calibrated net outward flux.
Read both the rim work and, separately, the uniform port probability
$P$ after one coherent choice among three full exchange matchings.
This probability reads the second exchange-energy moment as described
in the [spectral experiment](../../mesh_limit/inertia/NOTE.md).
Keep every field exit. Two of the six phase sites distinguish the
endpoints of a given pair. For write magnitude $q_i$,

$$
 \bar W_i(θ)=1-hF_{1i}\frac{2+\cos(q_iθ)}3,\qquad
 \bar P_i(θ)=\frac13+\frac{2bF_{2i}}9\frac{2+\cos(q_iθ)}3.
$$

At $θ=0,π/3,2π/3,π$ apply weights $(43,-48,-16,21)/6$ to the
four readings. Call this operation $D$. It returns $q^2$ on each
of the native cosines for $q=0,1,3$. The scale is the same as in
the [four-owner scan](../../mesh_limit/inertia/NOTE.md), but the
site-selection probability and the sign convention are different.
Define the two **signed** factors

$$
 A=\sum_i(-3D\bar W_i)=\sum_i q_i^2 hF_{1i},\qquad
 B=\sum_i\frac{m_i}M\left(-\frac{27}2 D\bar P_i\right)
   =\sum_i\frac{m_i}M q_i^2(-b)F_{2i}.
$$

| Isolated comparison | Unit winding mixture | Control mixture |
|---|---:|---:|
| Lower inertia | 12.27503870 | 12.27503870 |
| Each colour inertia | 12.03025297 | 12.03025297 |
| Total $M$ | 48.36579762 | 48.36579762 |
| Source factor $A$ | 5.89539935 | 5.89539935 |
| Receiver factor $B$ | 1.43731339 | −1.43731339 |

The [prediction](scans.json) for the inward coefficient of the initial
acceleration derivative is $C=π K^2 A B/(128c)$ with
$K=\sqrt2/(216π)$ and $c=1/\sqrt6$. With unit windings at source and
receiver it is **$2.21260036\times10^{-6}$** in the specified chart,
release hand and source rate units. The control reverses it. The
reader has no charge label, source distance or remote response as
input. The flux phase apparatus is sensitive to which exchanges
write electricity.

## Why the angular sums apply

At first order only one source contact is inserted. A hop out of the
ring has zero terminal overlap with every opening word. On side $e$,
the two real off-diagonal matrix elements give a signed swap mean
$hF_{1i}/3$. The corresponding coherent part of the odd mean is
$-hF_{1i}/6$. Thus summing the six source sides has exactly the
normalization of the [six-setting average](../ASYMPTOTIC.md#5-the-released-probe)
with work factor $-hF_{1i}$. Every two-step probe coherence has the
additional factor $b$. This accounts for both signs in $AB$.
The constant part of the work commutes with the probe. The coefficient
is per change of source rate, with the coherent contribution measured
against a zero-coherence insertion.

For each pair of active rings, a common offset between their centres
does not affect the leading centroid contraction. Its first spatial
correction to the quadratic kernel is even under opposite probe
corners, whereas the vector position is odd. The remaining directional
sum is $-3N/16$ for every unit separation direction $N$. In
[Scans.lean](Scans.lean), the first two consecutive cosines $r,s$
obey $r^2+s^2-rs=3/4$. The third is $s-r$. The opposite three
negate these cosines. The theorem `angular` proves the axial and
transverse sums after averaging the source directions.
The [independent ordered-pair check](test_scans.py) retains all
six source sides, six probe corners, four ordered products and all
16 centre offsets at three bearings.

The residual electric phases require care. First compensate the isolated
energy on each complete word, including the pair-dependent terms.
This is a commissioned coherent operation. The cross energies of
compact neutral groups are $O(R^{-2})$ by the
[longitudinal estimate](../ASYMPTOTIC.md#3-why-a-smooth-finite-window-keeps-the-continuum-coefficient).
The two residual detunings accumulated over the window are therefore
$O(R^{-1})$ individually. Their product times the single kernel could
contribute at order $R^{-2}$. Pair each active source edge with its
opposite and replace every other source tag's site by its opposite
about its own centre. The weighted centre dipole vanishes since
the three outer centre vectors sum to zero. Both the conditional
source difference dipole and mean dipole reverse exactly. The 5,184
choices of active tag, edge and spectator positions are checked in
integer coordinates. At leading order both detunings reverse. Their
product is even and the single kernel is odd, so the mixed term
cancels by the [smooth-window estimate](../all_contacts/NOTE.md#why-one-correction-suffices).
The phase error beyond dipole order is $O(R^{-2})$ and a bounded
midpoint shift changes the integrated linear kernel by $O(R^{-1})$.
The even kernel has unchanged leading coefficient.

At zero drive tracing over all source positions leaves mean dipole zero.
The averaged imaginary part of each probe coherence after isolated
calibration is $O(R^{-2})$, by expanding the sine of the residual phase.
Thus the initial velocity, required stop kick and acceleration derivative
in that kick are $O(R^{-2})$. The positive isolated curvature persists
for large $R$. The [rest adjustment](../RECOIL.md#why-cancelling-velocity-preserves-the-leading-acceleration)
uses the single-slot bound $O(R^{-1/2})$ on the kernel and
$O(R^{-1})$ on the source phase. Summed over $O(R)$ slots, the
rate derivative of the velocity is $O(R^{-1/2})$. The resulting
acceleration adjustment is $O(R^{-5/2})$. These steps use the original
smooth schedule and order of limits. The Lean identities verify
finite algebra, with propagation and the analytic limit as separate
arguments.

## Replicating the group

Keep any fixed finite numbers $n$ of source groups and $r$ of receiver
groups at bounded offsets as $R$ grows. Require disjoint local
neighbourhoods, independent winding draws and compensation of **all**
isolated pair phases, including those between units at the same end.
Each unit is neutral and has zero centre dipole, so the preceding
cancellation holds for this enlarged preparation. At first order the
source contributions add, giving $nA$. At the receiver the sum of
mass-weighted terms and the weighed mass both multiply by $r$.
Consequently the leading coefficient is $nC$ and the ratio to
the measured source mass $nM$ is $4.57472112\times10^{-8}$ for
unit windings. The [Lean proof](Scans.lean) verifies the cancellation
for arbitrary positive multiplicities. The records for several
multiplicities combine the local counters. No additional remote
simulation enters these predictions.

A common coefficient thus holds for copies of this one preparation.
Changing only the receiver winding mixture at fixed translation
inertia reverses it. Neither a composition-independent gravitational
constant nor a rest-energy calibration follows.

## Precision and replay

The simulated mean counters are rounded to $10^{-12}$. This introduces
at most $1.25\times10^{-13}$ error in inverse inertia, $3.2\times10^{-11}$
in each source factor and $1.44\times10^{-10}$ in each unweighted
receiver factor before display rounding. These bounds exclude finite
shot noise, instrument error and numerical quadrature. This isolated
regular-chart calculation uses no archive or measured acceleration.
The c5 flat costs $K_1=0.181289413124$, $K_2=0.543868239371$
are checked with an independent reciprocal-cell quadrature splitting
each quadrant along its diagonal.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.groups
d=model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/retarded/groups
python -B -m "$m.scans" --verify
python -B -m pytest -q -p no:cacheprovider -W error "$d/test_scans.py"
f="$PWD/$d/Scans.lean"
(cd Lean && lake env lean -j2 -DwarningAsError=true "$f")
~~~

The local Lean run used the matching prebuilt mathlib in
`../everything-settles/lean`.
