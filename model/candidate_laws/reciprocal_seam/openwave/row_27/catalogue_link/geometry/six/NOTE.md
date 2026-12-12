# Six regional comparisons bound the clock and optical sources together

**Five clock comparisons can miss a change in the optical source.** A source can raise the stress along a beam and lower it across the beam by the same amount. The [five-frame clock test](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StaticScalarReadout.lean) can give unchanged readings in every frame. Two-way light still samples the longitudinal change. Choosing a different layout with **six** frames resolves both source combinations, even for anisotropic stress and currents. The same rest frame and two longitudinal boosts already suffice for the light combination.

[Exact calculation](read.py) · [Weights and error bounds](readings.json) · [Controls](test_six.py) · [Lean](Six.lean) · [Finite-end comparison](../contour/NOTE.md)

The [reciprocal timing experiment](optical/NOTE.md) separates detector delays and isolates two propagation responses. A two-radius survey gives a conditional route to the fixed-volume area.

## What the observers need

Use a common orthonormal tetrad with signature $(-,+,+,+)$, with the blank beam along $z$. Each direction requires the three matched comparisons of the [Einstein paper](../../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex), equations `eq:record-three-estimates` and `eq:static-scalar-decoder`. In the same proper ball compare the entropy slope $s$ to independent material stress, the fixed-volume area slope $a$ to geometry, and their balance. With $\eta>0$, $C=4\pi\ell^4/15>0$, $\kappa=2\pi/\eta=8\pi G_N$, write
$$
X=G+\Lambda g-\kappa T,\qquad q(u)=X(u,u).
$$
For each future unit timelike $u$,
$$
\eta C q(u)=(s-2\pi C T_{uu})+\eta\{a+C(G_{uu}-\Lambda)\}-(s+\eta a).
$$
If the bulk, area and balance errors are at most $e_b,e_a,e_s$, respectively, each $|q|\le\epsilon=(e_b+\eta e_a+e_s)/(\eta C)$. This is the directional step of [QuantitativeSmallBall](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean). Use bounds on a matched contrast or propagate the two preparations' errors separately.

## Exact decoder

Let $r=\sqrt3$. Keep the rest reading $d$, average the next two as $A$, and the last three as $B$.
$$
(1,0,0,0),\quad(2,0,0,\pm r),\quad
(2,r,0,0),\quad (2,-r/2,\pm3/2,0).
$$
By opposite directions and the equal transverse second moments,
$d=X_{00}$, $A=4d+3X_{zz}$ and $B=4d+3(X_{xx}+X_{yy})/2$. With $k_\pm=(1,0,0,\pm1)$ this gives

| Residual | Decoder | Error bound |
|---|---|---|
| Lapse $L=(X_{00}+X_{xx}+X_{yy}+X_{zz})/2$ | $(A+2B)/6-3d/2$ | $2\epsilon$ |
| Light $O=(X(k_+,k_+)+X(k_-,k_-))/2$ | $(A-d)/3$ | $2\epsilon/3$ |
| $O-2L=-(X_{xx}+X_{yy})$ | $(8d-2B)/3$ | $10\epsilon/3$ |

Even each directed null residual is $O\pm r(q_+-q_-)/12$, using the two separate axial readings. The two axial coefficients $(2\pm r)/12$ are positive, so the same $2\epsilon/3$ bound holds. This does not calibrate one-way travel times.

**Sign check.** Trace reversal gives $L=R_{00}+\Lambda-\kappa(T_{00}+\sum_iT_{ii})/2$, exactly the paper's static sign. The null mean gives $O=R_{00}+R_{zz}-\kappa(T_{00}+T_{zz})$. The vacuum term cancels in $O$. On the stationary linearized branch after common vacuum subtraction, integrate on the same cylinder as the [contour](../contour/NOTE.md). Let $N$ be the outward flux of the gradient of the fractional clock rate $-h_{00}/2$, $F$ the inward bearing flux, and $B_{\rm end}$ the end-sheet correction. Then
$$
(F-B_{\rm end})-2N=-\kappa\int(T_{xx}+T_{yy})\,dV+\int(O-2L)\,dV.
$$
The regional error costs at most $\int 10\epsilon/3\,dV$ before survey, sampling and weak-field errors. Vanishing integrated transverse pressure requires separate support and conservation evidence. A positive corrected contour alone does not specify any single bearing.

## Why these bounds and counts are sharp

The paper's witness $X=\epsilon\,\mathrm{diag}(-1,5/3,5/3,5/3)$ has $q=\epsilon(2\gamma^2-5)/3$ for Lorentz factor $\gamma$. Every direction with $1\le\gamma\le2$ stays within allowance. It reaches all three bounds at once. No number of such contractions with just those allowances excludes it. In contrast $\mathrm{diag}(0,-1,0,1)$ vanishes on the paper's rest and four tetrahedral readings while $O=1$.

**Minimum for arbitrary symmetric forms.** Write $P=\mathrm{diag}(0,1,1,0)$ and $Z=I-P$. The two target coefficient matrices are $I/2$ and $Z$. Exact determination from fixed contractions requires both $P,Z$ in the span of the probe matrices $uu^\top$. Indeed a target outside their span distinguishes two forms giving the same data, even for a nonlinear decoder. Use ordinary Euclidean linear algebra on the coefficients in this paragraph.

Suppose at most five timelike probes suffice. They must span four dimensions since their matrices recover $I$. Write $P=UDU^\top$ using just the $k$ probes with nonzero weights as columns of $U$, with invertible diagonal $D$. Their span $W$ contains the transverse plane and a timelike vector, hence has dimension at least three. If it had dimension four, the product would have rank at least $8-k\ge3$ since $U$ can kill at most $k-4$ dimensions of the image of $DU^\top$. But $P$ has rank two. Thus $\dim W=3$. Since $Pe_0=0$ and all time entries are nonzero, $DU^\top e_0$ exhibits a dependence, so $k\ge4$. There can be only one probe outside $W$.

Take nonzero $y$ Euclidean-orthogonal to $W$. It is spacelike since orthogonality to a timelike vector implies $|y_0|<|\mathbf y|$. Yet $Zy=y$ since $W$ includes the transverse plane. Only the one outside probe could contribute to $Zy$, forcing $y$ parallel to a timelike vector. This contradiction proves the minimum. For light alone two timelike probes cannot realize $Z$ either. Two independent columns spanning its range would give both weights positive by positive definiteness there, whereas the Lorentz trace of $Z$ is zero. Three suffice as above.

**Scope.** Lean checks the contractions, signs, bounds and sharp witness. The dimension argument and the stationary metric interpretation are analytic. This is a measurement design. The [powered rim](../../../../row_26/catalogue_source/stress/total/retained/ledger/pump/restriction/NOTE.md) supplies a restricted modular response. It leaves the physical ball, stress normalization and matched area comparisons in these frames open. The six readings do not reconstruct the full tensor or optical shear. Predicting the clock interval and bearing of an identified signal still requires the common metric, boundary and instrument correspondence on the same source.

From RER with SymPy and pytest installed

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_27/catalogue_link/geometry/six
python3 -B "$d/read.py" --verify
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j2 -DwarningAsError=true "../$d/Six.lean")
~~~
