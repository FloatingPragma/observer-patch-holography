# Which electric price do the contact signs force?

**On the eleven-home tree, 54 odd frequencies after one calibration
determine every quadratic price difference on the 1,320 placements.**
All 840 hop rates and the other 786 signs follow. Extending this result
to the complete field requires additional comparisons and an identification
of the two prices.

[Experiment](q_quadratic.py) · [Record](q_quadratic.json) · [Tests](test_q_quadratic.py) · [Scalar lemmas](QQuadratic.lean) · [One circulation for monotone prices](q_shape.md)

## 2a · One visit on fresh copies

Use the [eleven-home registration](rail_work.md) GABCDEHJKLF, Level 202
r3000, release `20261203-electric-seams-v1`, shot 0, seed 2026120202,
manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
These are simulated follow-ups. Start with the unique tree flux of each
balanced placement, all other fields zero. Freeze spectators. Only the
tested link releases, for one matched continuing record of its two holders.
On separate copies measure the [full electric exchange](../../SPEC.md#the-local-comparison)
odd probability O or the label hop probability H.

Assume the off-diagonal −g is common and the diagonal price is a
homogeneous quadratic EᵀPE on the ten links up to constants common to
both orders. At GA two different +1 colours give H=sin²g=1/2, fixing g=π/4
on the short branch. For half the new-minus-old price d,

    w²=g²+d²,    H=g² sinc²w,    O=1/2−dg sinc²w.

For |d|≤.05, .78≤g≤.79, the magnitude of the negative d derivative
of O is g sinc²w [1−2(d/w)²(1−w cot w)] > .62, using sinc w ≥ 1−w²/6.
The g derivative has magnitude ≤|d|. Thus odd alone suffices there.
The held hops check the branch independently by d=g(1/2−O)/H when
H>0. At absolute errors ε≤.001 per frequency the calibration costs
≤1.001ε in g and the odd inverse ≤1.7ε in d within this box.

**Design before measuring.** For charge vector q of sum zero, write
EᵀPE=qᵀSq using the linear tree routing. Define
Rᵢⱼ=(eᵢ−eⱼ)ᵀS(eᵢ−eⱼ) on vertex units. Then qᵀSq=−Σᵢ<ⱼ qᵢqⱼRᵢⱼ.
Move a lower (−3) from i to vacancy j with three positives parked at T.
The measurement equation is

    2d/3 = Σₖ∈T (Rⱼₖ−Rᵢₖ).

There are 84 triples per oriented tree edge. Equal data for two prices
force the difference of each summand to vanish by taking all triples
of any four available sites. For each fixed k this equates the residual
R entries along every path avoiding k. In particular all edges meeting a
vertex have equal residuals by comparing each to the opposite pair along
the two-edge path. Connectedness propagates equality to all edges and then
all pairs. Thus the sole invisible quadratic is μ‖q‖², constant at 12μ.
This proof holds on any tree with at least six vertices. Conversely every
symmetric hollow R is attainable since S=−R/2 works on balanced q.

The 55 pair coefficients therefore need at least 54 scalar detunings
in this unrestricted class, even near a positive definite price. Select
the first independent rows in registered edge order and lexicographic
triple order. After setting R_LF=0 the integer determinant is −59049.
The exact largest absolute row sum extrapolating detunings is 37,
so held detuning errors cost at most 62.9ε. The reconstructed R
differences equal differences in **tree link counts** divided by 108.
All held probabilities agree within 5×10⁻¹³ in the replay. Removing
the final pivot leaves EF untested. Adding q_F²/108 passes the other 53
and moves that odd probability by more than .026.

## What remains on a complete field chart

Use [the free step](rail_work.md) from (E,v+KE) to (E+Kᵀv,v).
A real quadratic EᵀPE+2EᵀMy+yᵀNy with P,N symmetric is conserved on
**all inputs** exactly when

    NK=KP,       LK and KL are skew,       L=2M+PKᵀ.

Compare the bilinear and both pure terms at the two endpoints, as in
[RailWork](RailWork.lean). Thus P commutes with D=KᵀK. On each positive
singular block of K, P and N are the same symmetric matrix in paired
bases. The two skew conditions on entries x=Lᵢⱼ, y=Lⱼᵢ for singular
values s,t read tx+sy=sx+ty=0. Only skew blocks at equal positive
singular values survive, plus an arbitrary coupling of the two kernels.
The kernel parts of P,N are free. Staggered reversal (E,y)↦(E,KE−y)
flips the whole residual EᵀLy, so evenness kills **every** such coupling.
For example with K=I₂ the positive conserved 2H*/χ+2(E₁y₂−E₂y₁)
passes all zero-magnetic tests and fails reversal. If P=χI and reversal
holds, only a quadratic on ker Kᵀ remains beyond [H*](q_action.md).

**Conditional way to measure the moving part.** Assume the same electric
price governs the material detuning and the field at zero magnetic input.
For a sharp exchange adding j on link e, keep the same charge placement
and add an integer face circulation c on fresh copies. Then

    [dₑ(E+c)−dₑ(E)]/j = eᵀPc.

The face boundaries span im Kᵀ. Testing a basis against contacts whose
projections span each positive eigenspace of D forces P=χI there if the
answers equal χ eᵀc. Indeed P preserves those eigenspaces. A single cyclic
contact suffices on a simple spectrum if it sees every moving mode.
With all active links and a full graph cycle basis, the remaining price
difference factors through divergence. The same tree-placement proof
then leaves just μ‖div E‖². This term is constant under swaps on
Gauss-balanced inputs including the exterior links. If div E=q+b
with unequal fixed offsets, an exchange of j on i→k changes the term
by 2μj(bᵢ−bₖ). See the [rest-energy comparison](../row_15/q_offset.md).

**2a to 2b.** These full-chart conditions exceed the ten-link experiment.
The tree measures a restriction of P. The [phase test](q_action.md)
compares the action unit under supplied transfer. Neither identifies
the full conserved field price with the contact price, pays a controller
or fixes physical time or gravitational stress.

From RER run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.q_quadratic`.
