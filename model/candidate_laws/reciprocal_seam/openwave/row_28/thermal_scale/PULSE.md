# One stress comparison for a proposed horizon

**A single upper bound can identify the cut and force de Sitter curvature.**
Observer 0 and stationary partners survey a round cut of proper area
$A=4\pi a^2$. They compare one excitation against a blank. Let $M$ be
its relative entropy in nats on the complete stationary observer algebra.
Let $d>0$ be an independently established lower bound on the extra proper
energy density averaged over each shell throughout the accessible region.
On the branch below,

$$
M\le dA^2/6 \quad\Longrightarrow\quad
a=R,\qquad \Lambda_{\rm eff} A=12\pi .
$$

Here $R$ is the initially unknown horizon radius. The Level 202 records
do not yet supply this comparison.

## What must be calibrated

Use the [regular static round reconstruction](../vacuum_identity/README.md)
with $c=\hbar=k_B=1$. Its lapse $q$ is normalized at observer 0,
$U=dr/d\ell$ for proper radial length $\ell$, and $q(0)=U(0)=1$.
Both are positive out to a regular simple horizon at $R\ge a$.
Assume $g=q/U$ extends smoothly there with positive limit and
$\kappa=-\lim_{r\to R}Uq'>0$. Require nonnegative radial and angular
null Ricci readings $N,T$ throughout. No radial saturation is assumed.

Compare a unitary displacement of a faithful blank $\sigma$ with that
blank on the same algebra, leaving the central sector weights fixed.
Then $M=D(\rho'\Vert\sigma)=\Delta\langle-\log\sigma\rangle$ by equal
entropy, for finite readings. Require [regular horizon equilibrium](README.md#which-temperature-determines-the-geometry)
and the physical stress generator on that algebra, so the local weight
is $2\pi q/\kappa$ with no changing edge term. Use a test excitation on
the blank geometry, including all contributions to its stress difference.
The shell mean $s(r)$ of that difference is measured by stationary
observers in their orthonormal frames. Since $dV=r^2\,dr\,d\Omega/U$,

$$
M=\frac{8\pi^2}{\kappa}\int_0^R g r^2 s(r)\,dr .
$$

These are physical premises. The [finite KMS identity](../../../../../../Lean/Thermodynamics/CollarTemperatureReading.lean#L46-L58)
leaves the clock and energy conversion free. The [horizon split](../../../../../../Lean/Thermodynamics/HorizonThermalitySurface.lean#L18-L40)
and the [geometric modular theorem](https://github.com/FloatingPragma/observer-patch-holography/blob/887758b1f6446f92f2299e6b586d7b4c17691cf9/paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L4406-L4444)
do not establish this stress reading for the registered process.

## Why the upper bound suffices

The [boundary identity](../vacuum_identity/README.md#boundary-identity)
gives $g'=rgN/(2U^2)\ge0$ and
$J'=r^2gT+rg'$ for $J=rg(1-U^2)+r^2Uq'$.
Using $J(0)=0$ and $J(R)=Rg(R)-\kappa R^2$ yields
$\kappa R^2=\int_0^R g(1-r^2T)\,dr$.
Integration by parts now gives the exact excess

$$
\frac{\kappa M}{8\pi^2}-\frac{d\kappa R^4}{3}
=\int_0^R gr^2(s-d)\,dr
+\frac d3\int_0^R r(R^2-r^2)g'\,dr
+\frac{dR^2}{3}\int_0^R gr^2T\,dr .
$$

All three terms are nonnegative. Hence $M\ge 8\pi^2dR^4/3\ge dA^2/6$.
Equality forces $a=R$, $g=1$ and $T=0$. Thus $J=0$ everywhere,
so $[(q^2-1)/r^2]'=0$ and $q^2=U^2=1-r^2/R^2$.
This predicts the stationary clock ratios to observer 0. With the
[same vacuum stress reference](../volume_readout/VACUUM.md) it gives
$\Lambda_{\rm eff}=3/R^2$. For finite errors,
$R/a\le[6M_{\rm upper}/(d_{\rm lower}A_{\rm lower}^2)]^{1/4}$.
A ratio strictly below one rejects the premises. Exact saturation needs
an exact bound, including any unmeasured outer shells.

## Controls and existing records

* For de Sitter with $s=d$, the ratio $6M/(dA^2)$ is $(R/a)^4$.
  At the true horizon the [angular control](README.md#which-temperature-determines-the-geometry)
  $q^2=U^2=(1-r^2)(1-r^2/4)$ has $R=1$, $\kappa=3/4$ and ratio $4/3$.
* With the extra premise $N=0$, even a compact pulse with
  $Q=4\pi\int r^2s\,dr>0$ gives $M/(2\pi Q)=1/\kappa\ge R$.
  The same upper test against $a$ fails without that premise.
  Take $R=1$, $g=1+5r^4$ and
  $q^2=(1-r^2)(1+6r^2)+(5/3)r^2(1-r^6)$, $U=q/g$.
  Substitution gives $J=4r^5$, $T=0$, $N\ge0$ and $\kappa=2$.
  A constant excess only for $r\le1/2$ gives
  $M/(2\pi Q)=127/224$, an interior radius. The full positive floor
  would give $6M/(dA^2)=11/7$ at $a=1$ for $s=d$.
* The [free signed tour](../../row_26/vacuum_release/retarded/cold/region/disk/causal/NOTE.md)
  is compact. On the period-384 [simulated chart](../../row_26/vacuum_release/retarded/cold/region/disk/causal/readings.json)
  its work stays $1/18$ from age 0 to 6. The mean signed-arm relative
  entropy changes from 3.97159 to 3.89116 on the smaller disk and from
  7.85192 to 7.80950 on the larger disk. A stationary blank and autonomous unitary
  evolution on a complete algebra preserve each arm's relative entropy.
  These disks cannot serve as that algebra under this evolution.
  The [Level 202 two-face comparison](../local_equilibrium/README.md)
  also fails a common modular cost per work for the two local shifts.
  Neither measures the full response or a positive density floor.
  The [proper area of the proposed cut](../fixed_capacity/README.md)
  must also be established independently of the supplied level.
