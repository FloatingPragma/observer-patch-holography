# Three observers can compare gravity without agreeing on a time unit

**2a and 2b · 1 January 2027 · conditional test for a common physical description.** O, B and C measure one marked wave and the motion of nearby free probes. Their frequencies and relative accelerations can differ. The predicted change of one **ratio** is the same for all three. A finite interval and imperfect readouts suffice to reject a specified alternative in the example below.

## Two kinds of agreement

The [shared-order proposition](../../../../../paper/reality_as_consensus_protocol.tex#L1321-L1363) identifies copies of an original and keeps witnessed dependencies on specified observer books and cuts. An observer still knows how and when it received its copy. Enlarging the group can supply new order information. Preservation of the complete past uses the additional closure hypotheses in the proposition.

For physical equivalence fix the accessible comparisons, matching of preparations and events, information available at each decision, local units, frame maps and admissible instruments. Require agreement on shared outcomes and **all the resulting conditional probability laws**, including sequential experiments. A translation of the same comparison directly from O to C must agree with translation through B wherever both are defined, up to operations invisible on that domain. Actual transport around a loop is another experiment. An operationally invisible choice of calibration need never be fixed. A common account also has to predict the observations. Mutually consistent translations of a wrong prediction would fail.

On a limited domain this is an equivalence of restrictions. Adding a new comparison can split a class. In [the paired experiment](../../openwave/clock_response/paired/README.md), two descriptions agree on each separate frequency and disagree on the two answers recorded together. In the [relay experiment](SELECTION.md), changing the unobserved pairing of purchases leaves the **target distribution** determined under a measured response rule and a stated preparation constraint. Neither example identifies a full quantum field theory. With errors, test for one simultaneous fit using stated uncertainty sets. Chaining pairwise near-equalities does not define a transitive relation.

## One matched event and two preparations

Use a common pilot wave with phase in radians, future null covector $k$ and observer velocities $u_i$. Measure $\omega_i=-k\cdot u_i$. Change only the beam stress by $\Delta T=\rho\, k\otimes k$, holding the pilot, relative frames, other stress and cosmological term fixed at the event. This field-side relation needs independent verification. Write $E$ for the electric tidal tensor in the sign convention $X''=-EX$. The observable relative-acceleration matrix is $-E$. The [Einstein implication](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1887-L1905) and [tidal trace](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/FiveFrameTidalTrace.lean#L5-L22) then predict
$$
 Z_i=\Delta\frac{\operatorname{tr} E_i}{\omega_i^2}
   =\frac{\Delta\operatorname{Ric}(u_i,u_i)}{\omega_i^2}
   =\kappa\rho,\qquad i=O,B,C .
$$
The stress change has zero trace. The result uses the sourced equation with common normalization. Take the first variation on the infinitesimal branch, or use the finite equation on both preparations where justified. Finite errors in the sourced equation enter separately. We have not derived it from the repair books. Its OPH premises include the first law, full fixed-volume boundaries and the area and stationarity estimates.

For three initially comoving separations the initial second derivative in a local parameter $s$ acquires the factor $(d\tau/ds)^2$, because the initial relative velocity vanishes. Frequency acquires just $d\tau/ds$. The following finite test makes no differentiation of noisy dates and allows the observer's local count to run unevenly.

## Replace the instantaneous acceleration by two surveys

In each preparation each observer uses an initially orthonormal triad of equally distant comoving probes, normalized by the initial length. Take all three final distances from the reference body at one local sampling event. Measure the **unwrapped** pilot phase advance $\widehat\Phi>0$ across that same span. The initial length must still be reproducible at the end. Form
$$
 \widehat z=\frac{3-\sum_{i=1}^3(\widehat d_i^{\,\mathrm{end}}/\widehat d_i^{\,\mathrm{start}})^2}{\widehat\Phi^2}.
$$
The distance ratios need no common spatial orientation at the end. Subtract the quiet result from the illuminated result. The elapsed proper time $T$ appears only in the justification and error bounds. No conversion from a scheduler index enters.

**Finite bound.** In the linear relative-motion approximation use $v=\tau/T\in[0,1]$, a parallel frame, $J(0)=I$, $J'(0)=0$ and $J''=-A(v)J$ with $A=T^2 E$. Assume the following bounds in each run.

* $\|A(v)\|\le K<2$ and $\|A(v)-A(0)\|\le\delta$ in operator norm.
* The total error of the measured numerator relative to $3-\operatorname{tr}(J(1)^T J(1))$ is at most $\eta$. Include finite-size effects, initial alignment and velocity, unequal timing, the range reference and the detector in this bound.
* $|\widehat\Phi/(\omega_0 T)-1|\le h<1$ for the pilot frequency at release. This requires bounded phase drift and readout error, including cycle identification.

Put $M=1/(1-K/2)$. Then
$$
 \left|\widehat z-\frac{\operatorname{tr}E(0)}{\omega_0^2}\right|
 \le\frac{\eta+3\left[\delta+K^2 M/12+K^2 M^2/4+K(2h+h^2)\right]}{\widehat\Phi^2}.
$$

Indeed $J(v)=I-\int_0^v(v-s)A(s)J(s)\,ds$. Taking suprema gives $\sup\|J\|\le M$ and $\|J(v)-I\|\le KMv^2/2$. For $D=J(1)-I$,
$$
 \|D+A(0)/2\|\le\delta/2+K^2 M/24 .
$$
Expand $I-J(1)^TJ(1)=-D-D^T-D^TD$ and bound the trace by three times the operator norm. Converting $\operatorname{tr}A(0)$ to the numerator in measured phase units costs at most $3K(2h+h^2)$. This proves the bound. Add the two run bounds for $Z_i$. Choosing a shorter interval reduces the curvature remainder but can amplify fixed readout errors.

## Reserve C

Measure all frequency ratios independently, including the direct O to C ratio and the product via B, for the same pilot, units and matched frames. With exact ratios the two must agree. With uncertain ratios require a common feasible set. Construct intervals for $Z_O$ and $Z_B$ and predict their intersection at C **before** inspecting its tide. If the intersection is empty the common prediction already fails. Include the independent field interval for $\kappa\rho$ to test absolute strength. With no such interval the test concerns transfer only.

For a control take local frequencies $1,2,3$ and exact phase spans $1/10$ on each observer. In a flat quiet preparation set $E=0$. Illuminate with a plane wave having one nonzero transverse tidal eigenvalue $2\omega_i^2$. For example in coordinates with
$$
 ds^2=-2\,dU\,dV+dx^2+dy^2-2x^2 dU^2
$$
at $x=0$, the transverse equation is $x''=-2(\dot U)^2x$ and $R_{UU}=2$. Use phase $-U$, longitudinal geodesics with $\dot U=\omega_i$, $\dot V=1/(2\omega_i)$ and unit four-velocity. Replacing the last term by zero gives the quiet control. This is a supplied local solution with null stress. The exact finite reading in the Jacobi model is $\sin^2(\sqrt{2}/10)/(1/10)^2$ for every observer, close to 2. The dimensionless intervals do not have equal proper duration.

A change to constant curvature with isotropic $E=(2/3)I$ imitates the instantaneous trace at O. At C its normalized value is $2/9$. This rival changes the source interpretation. Both responses are evaluated by the same finite instrument. [Exact error budgets and numerical controls](common.py) keep the rival viable at O and reject it at C, including independent changes of local clock units. Run `python3 -IBS common.py`.

A trace cannot fix the Weyl response. The [four-date test](FOUR.md) asks for more of the tidal matrix using initially diverging probes. A classical wave can also pass this three-observer test. The [quantum echo comparison](ECHO.md) needs an independent mode preparation and coherent meter. The free radiative calculation and the sourced comparison use different preparations. Combining them requires the same calibrated field, records and gravity law.

[Two triads at two phase readings](TRIADS.md) cancel a changing common spatial readout. Their shape tests unequal stretching. The sum needs one further comparison of intervals on each observer’s own clock.
