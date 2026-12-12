# A closed contour compares light and release without assuming a round source

**One ray can turn outward while two opposite rays have a guaranteed inward mean.** For the signed weights of the [retained comparison](../../../../row_26/catalogue_source/stress/total/retained/NOTE.md), a supplied weak metric gives a finite test with four light paths. Time the two inner returns and the two outer returns. The inner pair takes longer, and the average direction change on each pair points inward. A freely released probe on the same control moves inward initially. This holds for every placement within the stated bounds.

**What comes from the law?** On 77348–77458 two [exchange clocks](../survey/late/NOTE.md) recover the stationary **field** work slope $25/1224$ per active fraction. The [replay](read.py) uses the same sixteen nonzero signed contributions. The positions, gravitational units, static metric response, light rays, station sheets and free probes below are supplied controls. Applying the implication to Reciprocal Seam needs a complete physical stress ledger, the Einstein response and the identification of these clocks, stations and signals on the same preparation. The calibrated exchange gains themselves remained equal.

[Choices](DESIGN.md) · [Interval results](readings.json) · [Independent integrations](test_contour.py) · [Finite algebra in Lean](Contour.lean) · [Earlier spherical comparison](../../../../row_26/vacuum_release/retarded/cold/region/disk/causal/shell/LIGHT.md)

[Support ledger](../../../../row_26/catalogue_source/stress/total/retained/ledger/NOTE.md) · [Mean release without fitted positions](../../../../row_26/catalogue_source/stress/total/retained/exterior/NOTE.md)

## What the observers would compare

Use first variations about a flat blank, speed of light one, signature $(-,+,+,+)$. Assume a stationary weak metric $\eta+h$ throughout each flight, a differentiable direct ray branch without a caustic and stationary stations. The two sheets of stations A and B have parallel blank locations $z=-L,+L$. Labels $b=(x,y)$ are surveyed in that blank. Station $A_b$ launches a mark to $B_b$ which returns it immediately. Keep the turn time calibrated. Compare the same labels across preparations. Each station reads the direction of propagation on **both** legs in its own frame, relative to the local sheet normal. The transverse axes are aligned in the blank. All quantities below are perturbations unless identified as blank data.

1. A reads the change $\delta\tau_A$ in proper time between emission and return. Compare the fractional rate $n_A$ to a common reference via the reception intervals of a stationary train of marks. Only differences of these rates enter. Define $S=(\delta\tau_A-4L n_A)/2$ up to a common additive constant.
2. Write $v_A^+,v_B^+$ for the transverse components of the outgoing direction at the two ends, and $v_B^-,v_A^-$ for those on return. Each vector is zero in the blank. Their measured combination is
   $$
   V=\tfrac12(v_B^+-v_A^++v_A^--v_B^-)=\nabla_b S .
   $$
   These are **two independent readings**. The equality predicts one from the other on the indicated branch. On any enclosing contour with outward normal $e$, a positive $J=-e\cdot V$ means a net inward turn. The instruments must measure these angular components independently of amplitude and slot labels.
3. Each sheet also needs a shape survey. Use the trace of its second fundamental form $H$ with the **same** normal orientation toward $+z$ on both sheets, positive for an expanding area element under positive normal offset. It can be read from the fractional derivative of transverse proper area under a calibrated normal offset. Independent bounds suffice.

### Why the boundary terms matter

Let $\zeta_A,\zeta_B$ be longitudinal displacements of the stations in a stationary chart and write $[f]=f_B-f_A$. Put $k_\pm=(1,0,0,\pm1)$ and $D_\pm=\tfrac12\int_{-L}^{L} h(k_\pm,k_\pm)\,dz$. The blank straight segment is stationary at fixed endpoints. Its first travel-time change is $D_\pm+[\zeta]$ because only longitudinal endpoint motion changes its length to first order. Thus

$$
 S=D+[\zeta],\quad D=(D_++D_-)/2=\tfrac12\int(h_{00}+h_{zz})\,dz,
 \qquad n_A=-h_{00}(A)/2
$$

in this normalization. A common change of time unit drops out of all differences.

To see how a measured angle enters, use the spatial covector $p_i/(-p_0)$ on the null ray. Its transverse difference between arrival and launch is $\nabla_b D_\pm$ by the endpoint variation of stationary travel time at fixed chart planes. Endpoint displacements transverse to the beam add the same straight-line tilt at both ends. Projecting onto each sheet's unit tangents in the stationary observer's rest space adds $-h_{0i}\pm\partial_i\zeta$ to the transverse covector. Indeed the time component of a lifted tangent is $h_{0i}$ and its longitudinal component is $\partial_i\zeta$ to this order. Adding the two propagation directions removes the shift terms and gives $V$.

In the same chart the measured sheet trace is
$$
 H=H_0-\Delta_\perp\zeta,\qquad
 H_0=\tfrac12\partial_z(h_{xx}+h_{yy})-\partial_x h_{xz}-\partial_y h_{yz}.
$$
For instance $z\mapsto z+f$ adds $[f]$ to the displacement difference, subtracts $[f]$ from $D$ and adds $\Delta_\perp f$ to $H_0$. Both observations are invariant. A stationary change of time synchronization contributes opposite endpoint shifts to the two flight times. No harmonic coordinate condition is needed.

## The finite-end contour law

Stationarity in the linearized Ricci tensor gives
$$
 R_{00}+R_{zz}=-\tfrac12\Delta_\perp(h_{00}+h_{zz})-\partial_z H_0 .
$$
This is the average of the two null contractions. For an arbitrary planar domain $U$ write $\mathcal C=U\times[-L,L]$. Integrating in depth gives $-\Delta_\perp S-[H]$. With $\kappa=8\pi G$ the linearized Einstein equation therefore predicts

$$
 \boxed{F(U)-B(U)=\kappa\int_{\mathcal C}(T_{00}+T_{zz})\,d^3x},
 \qquad F=\oint_{\partial U}J\,ds,\quad B=\int_U[H]\,d^2b.
$$

The null trace terms vanish and the $T_{0z}$ terms cancel under reversal. Area and contour elements here use blank units since the integrands are first variations. A direct control shows why the end survey matters. In flat space let the upper sheet move by $-|b|^2$ per unit perturbation. At radius $R$ the measured turn is $2R$ inward and the inner-minus-outer return at radii 2 and 4 is 24. Yet $[H]=4$ and $F-B=0$ exactly. Free release gives zero.

For nested circular contours let bars denote azimuthal means. Differentiating the mean gives $-2\pi R\,\bar S'(R)=F(R)$. If every cylinder contains the complete contrast with common $W=\int T_{00}$ and $P_z=\int T_{zz}$, put $\Delta f=f(R_1)-f(R_2)$, $R_1<R_2$. Then

$$
 \boxed{\Delta\overline{\delta\tau_A}
 =8G(W+P_z)\log(R_2/R_1)
 +\frac1\pi\int_{R_1}^{R_2} B(R)\,\frac{dR}{R}
 +4L\Delta\bar n_A .}
$$

This is a **differential** delay. Even perfect angular coverage does not remove the end term. A bound $|B|\le b_*$ costs at most $b_*\log(R_2/R_1)/\pi$ in the echo and $b_*$ in each flux. Add the independent clock error, sampling and linearization allowances. A uniform rate error $e$ per station costs at most $8Le$ in the corrected echo difference.

### Check the same source by release

Measure the initial inward acceleration relative to stationary stations of a probe released from rest. For their closed surface surrounding the same source let $A$ denote the integral of the inward component. The weak geodesic acceleration is $\nabla h_{00}/2$, so the divergence law gives
$$
 2A=\kappa(W+P_z+P_x+P_y),\qquad 2A-(F-B)=\kappa(P_x+P_y).
$$
This is an independent closure test without fitting $G$ to either observation. It requires the two enclosures to contain the same complete contrast. A stationary conserved spatial stress with no residual outer traction moment has each integrated $P_i=0$ by integrating $\partial_j(x_i T_{ji})$ for fixed $i$. Include support forces and momentum drift when this fails. See [finite force balance](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StaticMassFlux.lean). On that branch the sphere-mean inward acceleration is $GW/r^2$. This says nothing about an exact pointwise inverse square law for an asymmetric distribution.

### Three orientations eliminate unknown integrated pressures

There is a second test if the support stresses are difficult to separate. Use three independently aligned sets of sheets with mutually orthogonal blank normals. Enclose the same complete stationary contrast on all three and on the release surface. For corrected light fluxes $C_i=F_i-B_i$, [Lean](Contour.lean) checks the cancellation
$$
 \boxed{C_x+C_y+C_z-2A=2\kappa W}.
$$
It requires no vanishing integrated pressure. In fact $C_i=\kappa(W+P_i)$, so each diagonal stress occurs once in the sum and once in $2A$. Currents already cancelled in the two-leg comparison. If the three corrected fluxes each have error at most $e$ and the release integral has error $f$, the cost is at most $3e+2f$ before the uncertainty in the independent energy or geometric branch. Changing the transverse pressures can spoil a single-axis equality even with perfect clocks. Missing a support's energy still spoils the triad. The [independent check](test_contour.py) integrates all three disks and a sphere for the following pressure-free fixture. The four-ray bound below applies to the chosen orientation only.

## How many rays are needed in one bounded control?

Use the archived contacts of **20261203-electric-seams-v1**, run **level202-r7904**, manifest SHA-256 **c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac**. The work profile is a simulated follow-up. The positive terms total $p=8165/249696$ and the negative magnitude is $n=3065/249696$. Keep both. Assign each weight as the **variation** of a static spherical mass with exterior potential $\Phi_j=Gm_j/d_j$. Negative increments can describe removal from a positive blank. One can use small disjoint or overlapping spherical densities whose exteriors cover all rays and probe positions. Use the linear response about flat space, neglecting products of perturbations. The supplied metric has $h_{00}=2\Phi$, $h_{ij}=2\Phi\delta_{ij}$ and zero shift, with $\Phi=\sum_j\Phi_j$. The pressure vanishes at this order. Gravity and light units are fixed at $G=c=1$ in the numerical fixture.

Hold the sheets fixed in these isotropic coordinates with $L=16$ and $\zeta=0$. Atom centres have transverse positions $q$ with $|q|\le1$ and depths $|z|\le1$. At $b=Re$ put $q_e=e\cdot q$, $\rho=|b-q|$, $h_\pm=L\pm z$ and $d_\pm=\sqrt{h_\pm^2+\rho^2}$. One signed contribution is

$$
 S_j=2Gm_j\sum_\pm\operatorname{asinh}(h_\pm/\rho),\quad
 J_j=2Gm_j\frac{R-q_e}{\rho^2}\sum_\pm\frac{h_\pm}{d_\pm},
 \qquad n_{A,j}=-Gm_j/d_+ .
$$

Two opposite paths at each radius give rigorous sign bounds without measuring a whole ring in **this class**. Keep the same azimuth pair through the two radii. For each unit mass the infinite-depth value of $RJ/(4G)$ averaged over opposite positions is
$$
 \frac12\left(\frac{1-s}{1-2s+t}+\frac{1+s}{1+2s+t}\right)
 =\frac{1+t-2s^2}{(1+t)^2-4s^2},\quad
 s=q_e/R,\quad t=|q|^2/R^2.
$$
The last fraction increases with $s^2$. It lies between $1/(1+t)$ and $1/(1-t)$ because $s^2\le t<1$. For either end the loss replaces $1/\rho^2$ by $(1-h/d)/\rho^2=1/[d(d+h)]\le1/(2D_*^2)$ with clearance $D_*=L-1$. Averaging $R(R-q_e)$ over the two positions gives $R^2$. Therefore the finite response per unit mass lies between
$$
 l(R)=\frac{1}{1+R^{-2}}-\frac{R^2}{2D_*^2},
 \qquad u(R)=\frac{1}{1-R^{-2}} .
$$
The signed lower bound is $p\,l-n\,u$ and the upper is $p\,u-n\,l$. For the paired echo integrate those bounds with measure $8G\,dR/R$. The integrals of $l,u$ against $dR/R$ are $\tfrac12\log(R^2+1)-R^2/(4D_*^2)$ and $\tfrac12\log(R^2-1)$ at the endpoints. The lapse derivative of each signed contribution is $Gm_j(R-q_e)/d_+^3$. Since the mean of $R-q_e$ across the pair is $R$, add a signed lapse uncertainty of at most $4LG(p+n)(R_2^2-R_1^2)/(2D_*^3)$ in the raw return. These estimates include finite depth and angular sampling together.

A coarser guarantee needs only rational margins. Over the whole interval $2\le R\le4$ use $l\ge 4/5-16/450$, $u\le4/3$ and $4/R\ge1$. The [finite bound](Contour.lean) gives paired inward turn above $43/5000$ everywhere. Integrating over width two and subtracting the endpoint uncertainty leaves the raw return difference above $29/1000$. The tighter bounds below integrate before rounding.

At a separate probe direction $e$ on the sphere of radius $r=8$, each unit mass contributes $G(1-tx)/[r^2(1-2tx+t^2)^{3/2}]$ to initial inward acceleration, now with $t=$ centre distance divided by $r$ and $x=$ cosine relative to $e$. Its derivative in $x$ has sign $t(2-tx-t^2)\ge0$. Thus the dimensionless factor lies between $(1+t)^{-2}$ and $(1-t)^{-2}$. Use $t\le\sqrt2/8$ for a placement-independent signed lower bound.

| First variation | [Supplied positions](DESIGN.md), opposite x directions | Bounds valid at every allowed placement |
|---|---:|---:|
| Pair mean inward turn, radius 2 | 0.04551782 | 0.019005 to 0.067778 |
| Pair mean inward turn, radius 4 | 0.02039676 | 0.016520 to 0.023764 |
| Inner minus outer mean proper return | 0.11672972 | 0.072440 to 0.156853 |
| Inward probe acceleration at radius 8 | 0.00027450 and 0.00037589 | above 0.00008594 in every direction |

For a single-ray control put all positive increments at $x=-0.98$ and negative ones at $x=+0.98$, with $y=z=0$. The single $+x$ ray at radius 2 turns **outward** by 0.00488919. The opposite-pair bounds still pass. One arbitrary azimuth cannot guarantee the inner angular sign in this class. For equal absolute errors on individual directional components bounded by $e_v$, each paired inward reading costs at most $2e_v$. An error $e_\tau$ per measured round-trip variation costs at most $2e_\tau$ in the contrast. These allowances still require control of systematic geometry and weak-field errors. The ideal full-circle logarithmic term is 0.11325934. Differences from a two-azimuth proper return include angular sampling, finite ends and station rates.

[Lean](Contour.lean) checks the scalar cancellations and inequalities. The differential geometry, integration and identification of the instruments are separate premises. The [tests](test_contour.py) check the stationary tensor identity symbolically, integrate the two ray slopes and the physical cap traces independently, and compare the free probe to a nearby rate gradient. The numerical quadratures are cross-checks. The bounds in the receipt use exact rational arithmetic and Arb at 160 bits with intervals recorded in trillionths.

From RER use Python with python-flint, NumPy, SymPy and the upstream clock dependencies. Omit the full option when the release drive is unavailable.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link.geometry.contour
d=$(printf %s "$m" | tr . /)
PYTHONPATH="../large-defect-collider:$PWD" python3 -B -m "$m.read" --verify --full
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -DwarningAsError=true "../$d/Contour.lean")
~~~
