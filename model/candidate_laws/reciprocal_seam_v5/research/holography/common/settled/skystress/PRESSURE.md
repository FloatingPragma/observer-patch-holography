# How two turns and a pressure comparison can replace ten boosts

**2a · Observation.** On the [same six homes](README.md), the two orders of two operations give distinct spatial turns of the three exterior detector means at identical BD availability. The resulting group is sufficient to isolate a scalar pressure if signed local stress readings have these symmetries. A return test distinguishes marker conservation from the transmitted signal.

**2b · Implication.** On the reference sky, fix a static, separately conserved stress increment with homogeneous normal density. If the two local symmetries hold, equal pressure at any two different lapses forces the vacuum tensor on the connected region. The proof also gives a second route via independent work. Neither pressure nor work has been calibrated by the guide.

[Receipt and pins](pressure.json) · [Replay](pressure.py) · [Tests](test_pressure.py) · [Finite proof](Ward.lean)

## What the observers can turn

Use the recorded v5 fork, D,B,A,C,H,J in [registered order](../sky/sky.py). Vary $p=\Pr(BD)$ on controlled copies keeping both conditional placements fair. All derivatives below refer to the fair reference, in one fixed frame. The measurements are computed follow-ups, with $10^{-12}$ numerical checks. No flight time is read from the scheduling order.

Write $U$ for one AC pulse, $F_C$ for the [balanced helper test](normal.py). Retain the success bit. On the four input sites the accepted operator of $F_C$ multiplies C by $i$ relative to the others, with common attenuation $1/\sqrt 2$. The AC pulse acts there as $\exp(i\pi X/4)$ up to phase. Compare $F_C U$ and $U F_C$ on the signed X,Y,Z inputs, with the two [inside and outside analyzers](../sky/sky.py). Each order has visit counts $(4,12,21,19,6,0)$ and success probability $1/2$ independent of the placement and $p$. The accepted BD block is the same scalar in both. The exterior means turn as

$$
 R(x,y,z)=(-z,x,-y),\qquad S(x,y,z)=(-y,z,-x).
$$

The product $RS$ is the half turn about X. Conjugation cycles the axes. The group consists of the four even sign changes times the three cyclic permutations. For an energy current $j$ and symmetric stress $M$ at a fixed cell, invariance $Rj=j$, $RMR^\top=M$ and likewise for $S$ forces $j=0$, $M=P I$. A single turn leaves $(1,1,-1)$ and its traceless dyad invariant. This control also shows why testing just one axis fails. The algebra is checked in `turns`.

These are observed detector rotations. For the physical implication compare signed transfers across opposite faces and the normal work on the axes and pair bisectors, before and after these turns of a **local** orthonormal frame at the same cell. The incremental work must be referred to the same physical volume change, with selector and exposure costs accounted. At nonzero radius the measured rotations around the sky centre move the cell. Transporting the local tests there, or proving the same symmetries of the local response functional, is an extra premise. A spherically invariant pattern about a single centre allows radial shear.

## A finite balance test

Assume the [normal calibration](README.md) with full spatial homogeneity so $\rho=\partial_p T_{nn}=3\ln 2/(8\pi^2a^4)$, and let $P$ denote the corresponding local pressure derivative. On the static reference $N=\sqrt{1-r^2}$, a time independent isotropic increment without external force satisfies
$$
 dP+(\rho+P)d\log N=0,\qquad N_i(\rho+P_i)=N_j(\rho+P_j).
$$
The first equation is the spatial component of stress conservation, with the acceleration of the static frame $d\log N$. Equivalently test integrated pressure and weight balance between neighboring stations directly. This applies to a separately conserved increment on the reference metric. A varying metric acting on an unsubtracted background may contribute additional connection terms. Include any apparatus recoil or exchange of momentum with external sources.

The second equation on a connected set is sufficient. If $P_i=P_j$ for $N_i\ne N_j$, or pressure stays bounded out to $N\to0$, the common value vanishes. Then $P=-\rho$ everywhere with positive lapse. Under exact balance, $|P_i-P_j|\le\epsilon$ bounds $|\rho+P_i|$ by $N_j\epsilon/|N_i-N_j|$. With residual $\delta$ between the two balances, add $\delta/|N_i-N_j|$. Without a rim or pressure comparison $P=-\rho+C/N$ survives. Without local isotropy even bounded, regular static pressure can differ. For example $P_r=-\rho+C N^2$ and $P_t=P_r-3Cr^2/2$ satisfy $d(NP_r)+\rho\,dN+2N(P_r-P_t)\,dr/r=0$.

With signature $(-+++)$ this gives $\partial_p T=-\rho\,g$ in the fixed orthonormal frame. Every unit timelike contraction is $\rho$, including all [ten probes](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean). An isotropic pressure error enters those probes with coefficients $0,16/9,8$. See `twoMeters`, `allCells` and `contraction`. If the de Sitter family describes the actual geometry, $a^2=L^2(1-p)$ and $G\ln 2=\pi L^2$, its Einstein tensor in corresponding orthonormal frames has derivative $-6\eta/a^2=-8\pi G\rho\,\eta$ at the fair point. This conditional comparison concerns a homogeneous variation. It does not address arbitrary inhomogeneous sources.

## Why exchange conservation alone is insufficient

A complementary local test transports the same adiabatic cell across a lapse gradient at fixed Killing volume $NV$. In the affine sky chart a small equal coordinate box has this property, with radial length proportional to $1/N$ and unchanged transverse lengths. For *matter transported with the cell*, mass and heat exchange absent, local work and redshift imply
$$
 dE_\infty=\rho V\,dN-NP_r\,dV=V(\rho+P_r)dN.
$$
A constant measured incremental Killing energy therefore implies $P_r=-\rho$ (`work`). A succession of different samples at equal coordinate volume does not implement this intervention.

One BD visit gives opposite marked transfer slopes $1/4$ each. On the [three return settings](../sky/balls.py), keep the sharp primary BD antecedent and all outputs. The derivative in $p$ of its total marker count is one. The derivative of its D click is instead $N^2/2$. Indeed the D analysis row lives on D,B,A and has A probability $r^2$, leaving $1-r^2$ for D,B together. The B row lives on C,H,J. A further BD pulse gives a held-out B gain $N^2/4$.

| $r$ | BD-origin D slope | B gain | D slope hiding origin |
|---|---|---|---|
| $19/32$ | $663/2048$ | $663/4096$ | $151/1024$ |
| $3/4$ | $7/32$ | $7/64$ | $-1/16$ |
| $7/8$ | $15/128$ | $15/256$ | $-17/64$ |

Marking the intermediate position changes all three D readings. If either count were treated as transported energy with constant $w=P_r/\rho$, the power law $E_\infty\propto N^{1+w}$ would give $w=-1$ from total availability and $w=+1$ from the D port. The latter also violates the homogeneous equal-cell hypothesis. The different pulse words vary the aperture and scatter a fixed inventory. They give no independent pressure measurement. The useful extra test is signed work on a held material cell, or the pressure equality and static momentum balance above.

From RER run

```sh
.venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.skystress.pressure
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/skystress
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/skystress/Ward.lean)
```
