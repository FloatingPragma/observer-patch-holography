# What if all three source contacts open together?

Owner $B$ can give $CB,BA,AD$ exactly the same schedule. **Opening all three still fails the equal-work test.** The outer two contacts accumulate a phase while the source waits. The owners can measure that phase in isolation. With one additional phase setting shared by the two outer sites, the leading inward response then depends only on the sum of the three opening work changes **within the lower-tag family**. The final control shows why this does not extend to all preparations of the same stocks. The [existing four-site replay](../source/NOTE.md) drove only the middle contact.

## The comparison

Keep the [four owners and their two work and recoil readers](../source/NOTE.md), the twelve equally weighted placements and the [common ramp and plateau](../ASYMPTOTIC.md#one-schedule-for-every-receiver). Let $r=(r_1,r_2,r_3)$ be the three real sign means in path order, fixed independently of placement. Draw relative signs as in the [source calculation](../source/source.py). At source record $s$ open all three internal contacts with the same exposure $\epsilon f(cs/(2B))$ on each. The $B$ in the window denotes the range band. All other source contacts stay parked. In a slot the generator is the sum of the three odd projectors. A fixed sequential order within each slot has the same first derivative at zero exposure. Fields advance between slots.

On fresh copies the owners measure the opening work $W$, the direction-averaged derivative $b$ of lower-tag velocity per phase impulse, and their changes between preparations. In the regular chart, writing $F_A$ for the one-hop visibility and counting the six exterior cost readings in $W$,

$$
 W=(15-F_A\textstyle\sum_i r_i)/4,\qquad
 b=F_A\textstyle\sum_i r_i/24,\qquad \Delta W=-6\Delta b .
$$

The receiver reports the change in initial acceleration per source rate, $D=\partial_\epsilon\Delta\ddot X|_0$, in face pitches and hand units. Use either the [two alternate triples](../ASYMPTOTIC.md#the-measured-comparison) or the [six-site packet stopped by measured work](../RECOIL.md). Define

$$
 C_* = F_2 q^2p^2\pi K^2/(128c),\qquad q=4,\quad |p|=3.
$$

Compare both banks below with $(1,0,1)$. They have equal $\Delta W=F_A/16$, equal $b$ and the same measured kick bins. The table gives the leading coefficient of $-C_* N/R^2$ in $D$.

| Sign means | All three, ordinary average over seven release times below | All three, phase corrected, any plateau release |
|---|---:|---:|
| $(1,-1/4,1)$ | $F_A/16$ | $F_A/16$ |
| $(7/8,0,7/8)$ | $0$ | $F_A/16$ |

Every entry has an $o(R^{-2})$ acceleration remainder. Zero in the first column allows an oscillating response on individual releases.

The [regular-chart calculation](NUMERICS.md) compares individual releases against these predictions. Its [recorded means](results.json) test the size of the finite-range corrections. The seven-time average below is a separate analytic control.

## One independently readable phase

Write $G$ for the inverse owner Laplacian on neutral differences and $\mathcal R_{xy}=G_{xx}+G_{yy}-2G_{xy}$ for the effective resistance between owners. With the lower at $x$, the four charges in thirds are $Q_x=\mathbf1-4e_x$ on this set. The [phase per field advance](../ASYMPTOTIC.md#1-reduce-the-two-local-records-to-a-causal-kernel) is $V_x=Q_x^\top GQ_x/108$. Inversion interchanges $A,B$ and $C,D$. Expanding the two quadratic forms, the identical diagonals cancel and $CA$ has the same resistance as $BD$. Hence

$$
 \Omega=V_C-V_B=V_D-V_A=(\mathcal R_{CD}-\mathcal R_{CB})/27 .
$$

This phase is separated from zero. On large periodic honeycombs all edges have resistance $2(n-1)/(3n)$ by symmetry and the trace of the Laplacian times its inverse on the $n-1$ nonconstant modes. The unit flow from $C$ to $D$ crosses three disjoint cuts of sizes $3,6,3$ around $C$, its first neighbourhood and $D$, since $C,D$ are three hops apart. Cauchy–Schwarz gives resistance at least $5/6$. The three-edge path gives an upper bound of three. Passing to the plane gives $1/162\le\Omega\le 1/9$.

For a direct calibration use all positive signs, wait one isolated field comparison, then put phase $\gamma$ on the lower at $C$. The unconditional $CB$ odd probability is $(1-F_A\cos(\gamma-\Omega))/4$. The two readings at $0,\pi/2$ recover the angle independently of any probe. The $D$ end must agree and the middle phase must vanish. The **corrected** schedule applies
$U_s=\exp[is\Omega(\Pi_C+\Pi_D)]$ immediately before the three contacts and $U_s^\dagger$ immediately afterwards. Here $\Pi_x$ selects the lower at $x$. The setting comes from the two local quadratures. It supplies no receiver range or acceleration. With no correction use $U_s=I$.

The owners need only **one constant phase after each field comparison**. Set $J=U_1$ and let $F$ be the field advance. Since $F$ leaves the material locations fixed, $U_s F U_{s-1}^\dagger=JF$. The entire sequence of conjugated slots therefore reduces to the ordinary three-contact openings separated by $JF$, with a final $U_T^\dagger$ invisible on tracing out the source. In this sector each of $C,D$ carries either a colour or the lower. Thus $\Pi_x=(1-Q(x))/4$ with charge in thirds. Up to a common phase, $J$ is a product of two local charge phases. On the [Gauss-calibrated preparation](../../../../../SPEC.md#electric-seams) these are also products of outward electric flux phases. This is a commissioned control on the source. The free field law stays fixed.

## Why the uncorrected drive fails

At zero rate the derivative inserts just one contact at one slot. Other contacts need not commute with it. A pair of colours is symmetric and exchanges quietly. When the lower participates, tracing the terminal source selects that edge's coherence, with work multiplier $-F_A\Delta r_i/4$ relative to the response per work in the [two-order calculation](../ASYMPTOTIC.md#1-reduce-the-two-local-records-to-a-causal-kernel). Thus the middle-only sign change retains its whole coefficient when the other two contacts open too.

**Opening the six exterior contacts as well** leaves this derivative unchanged. Each exterior exchange brings an upper to a site occupied initially only by colours or the lower. The terminal source is orthogonal to every unperturbed word, since field waits and phase settings preserve the material labels. The identity half of that odd projector commutes with the probe. Thus all nine contacts used in the opening work comparison may participate at the same rate. This extension holds at one insertion. Two exchanges could return an exterior word. The equality of the charge and lower-tag phase settings also uses only the original four-site support.

For an outside edge its isolated term in the source phase $\alpha$ is $\pm\Omega s$. The remaining source and probe phases are $\eta s,\nu T$ respectively, where $\eta,\nu=O(R^{-2})$ by the [neutral path estimate](../ASYMPTOTIC.md#3-why-a-smooth-finite-window-keeps-the-continuum-coefficient). The isolated probe phase cancels by symmetry for a triple or by the separate receiver calibration. For fixed lag $n=T-s$ the two kernel factors $\operatorname{Im}\cosh(qpH)$ and $\operatorname{Im}\sinh(qpH)$ depend only on $n$. Both are $O(R^{-1/2})$ or smaller over the active window and vanish before causal contact. Each term as a function of $T$ is therefore a sum of carriers $e^{\pm i\Omega T}$ times envelopes containing

$$
 f(c(T-n)/(2B))\,e^{i(\pm\eta(T-n)\pm\nu T)}
$$

and lag-only factors. Extend the ramp by zero at negative arguments.

Choose $d$ the nearest integer to $\pi/\Omega$. On fresh copies release at $T,T+d,\ldots,T+6d$, with probabilities given by the coefficients of

$$
 \left(\frac{1-2\cos(d\Omega)z+z^2}{2-2\cos(d\Omega)}\right)^3 .
$$

They are positive and sum to one. The stride is fixed as the band grows. Start inside the allowed plateau with room for the last release. The polynomial has a triple zero at each $e^{\pm id\Omega}$. Thus constant, linear and quadratic Taylor terms of each envelope cancel. Its third derivative is $O(R^{-3})$ times the kernel bound, uniformly for $O(R)$ possible lags. The averaged exterior contribution is $O(R^{-5/2})$. A release-independent inverse-square coefficient would survive this positive average unchanged. This rules out equality of the two leading coefficients across the plateau for the bare drive.

## Why one correction suffices

The conjugated contacts remove precisely $\pm\Omega s$. On every edge $\alpha,\beta=O(R^{-1})$ after isolated calibration. There is one extra issue. The mean of the two source charge words on an outer contact can have nonzero dipole, so $\beta$ need not have the smaller order used for the middle edge.

* For the even kernel the weight $\cos\alpha\cos\beta$ differs from one by $O(R^{-2})$ in scaled smooth norms. The [positive frequency estimate](../ASYMPTOTIC.md#3-why-a-smooth-finite-window-keeps-the-continuum-coefficient) bounds its change to the summed quadratic term by $O(R^{-3})$. Higher powers remain negligible. The angular sum in [section 5](../ASYMPTOTIC.md#5-the-released-probe) is unchanged for each contact. Its dual direction runs over all six rotations. Its common midpoint offset cancels with the opposite setting because the quadratic expression is even in the source direction.
* For the mixed term the weight $\sin\alpha\sin\beta$ is $O(R^{-2})$ in the same norms. The cube and higher terms of $\sinh$ cost at most $O(R^{-5/2})$ after summation by the uniform kernel bound. The linear term can be order $R^{-2}$. Invert the source placement about its centre while keeping the probe fixed. Both the source charge difference and the mean-source dipole reverse, so the leading cross phases both reverse. Each scaled phase has error $O(R^{-2})$ beyond its leading $O(R^{-1})$ term by the neutral path estimate. Thus the leading weight is even under this inversion. The weighted sum of the linear $H$ has order one before that weight's $R^{-2}$ factor. Its leading part is odd in the source direction by the one-factor frequency estimate and longitudinal projector formula. Bounded midpoint translations change that leading sum by $O(R^{-1})$. The leading mixed term therefore cancels between the two placements.

Consequently for any of these sign banks the phase-corrected derivative is
$$
 D=-C_*\Delta W\,N/R^2+o(R^{-2}).
$$
The equality concerns total **opening** work. The energy spent making and correcting the drive is outside this measurement.

## Rest, finite size and scope

For the six-site probe at zero rate, the four equally likely source words have pointwise mean charge zero. The four residual phases on each probe hop are $O(R^{-1})$ with zero mean, since cross energy is linear in the source charge. Their mean sine is $O(R^{-3})$. Thus the zero-rate velocity, required rest kick and acceleration gradient in that kick are $O(R^{-3})$, using the [positive limiting recoil](../RECOIL.md#why-a-small-rest-setting-exists). For either drive the derivative of velocity in source rate is at most $O(R^{1/2})$ by the slot bound on both kernels. The implicit rest kick derivative has the same bound. Its acceleration correction is $O(R^{-5/2})$, as is the effect of using the small initial kick in the direct rate derivative. This justifies the zero-kick leading calculation for both receiver protocols.

The [sphere transfer and finite rate bounds](../ASYMPTOTIC.md#6-a-finite-sphere-sequence) keep the same orders. Each slot has three bounded insertions, or nine if the exterior also opens. The isolated phase error on a sphere with pitch count $L$ is $O(L^{-2})$. Take $R^4/L\to0$ and the common nonzero rate $\epsilon=o(B^{-4})$ when replacing the derivative by a normalized finite comparison. A separate phase calibration error $\delta$ changes the derivative by at most $O(R^2|\delta|)$ from summing $O(s|\delta|)$ per slot. Thus $|\delta|=o(R^{-4})$ suffices for this bound. Actual counting and timing precision have not been tested.

Within this preparation the correction makes equal opening work predict equal leading acceleration. Since $\Delta W=-6\Delta b$, it also selects a change of **inverse** tag inertia. For the two central changes $-1/8,-1/4$ the ratio of work changes remains $2$ while the ratio of changes in $1/b$ is $15/7$. The correction supplies no universal coupling to the inertial mass of a freely moving body.

## Same four stocks, same recoil tag, different writing partner

Here is a further analytic control for the corrected drive. Keep all four distinct stocks and their original charges. Give the three colours the local analyzer labels red, blue and green. In **both** banks the source owners now follow the red tag, giving the same phase impulse to red on separate recoil copies. They compare the nine opening odd probabilities, both red impulse tables and the stopped probe's acceleration. The preparation changes from the earlier symmetric colour sum.

Choose one of the three internal edges uniformly and a word $w$ uniformly among all 24 permutations. Prepare the equal superposition of $w$ and the word with those two sites exchanged, with relative sign $s=\pm1$. Give each term its own minimum field and the same c5 vacuum prescription as before. Every sharp material word has probability $1/24$ after averaging in either bank. Use the following conditional means of $s$ for $0<a\le1$.

* In the writing bank set the mean to $a$ when the chosen partners are red and lower.
* In the silent bank set the mean to $a F_A$ when the chosen partners are red and blue. Use the independently measured one-hop visibility for this setting.
* In every other case set the mean to zero. Keep every trial.

On a given internal contact the chosen edge and designated pair occur together with probability $(1/3)(1/6)=1/18$. An exchange on a different edge has no terminal overlap because the four stocks are distinct. The red and lower exchange has visibility $F_A$. The red and blue exchange has visibility one because their charges agree. Hence the mean dressed swap is $x=aF_A/18$ on **each** internal contact in both banks. It is zero on every exterior contact. All nine odd probabilities match separately. The only surviving opening coherences carry the red tag, so the kick changes each internal swap mean to $x\cos(k\cdot d_e)$ with $d_e$ the owner displacement. The half-exchange high and low bins also match individually. Their diagonal parts follow the identical sharp populations and their cross terms are the same $x$ times the signed sine of the kick. Averaging the velocity derivatives gives

$$
 W=9/2-aF_A/12,\qquad
 M=\tfrac12 x\left\langle\sum_e d_e d_e^\top\right\rangle
   = (aF_A/72)I .
$$

Change $a$ from one to one half. Both banks gain $F_A/24$ in opening work and double the red tag's inferred inertia. Their charge distributions, including the source dipole statistics, still agree. At first order the **writing** contact has exactly the same two charge words and two positive spectators as the corrected calculation above, with multiplier $-\Delta x/2$ per contact. Its acceleration change is $-C_* (F_A/24)N/R^2+o(R^{-2})$. For the **silent** pair exchanging the two colours writes zero flux, commutes with the parked field and has zero retarded commutator with the receiver. Every other changing coherence is absent. The acceleration derivative is therefore exactly zero, including the rest adjustment. This is a one-insertion result. Subsequent exchanges can connect other words.

Measuring the two partner labels jointly with odd parity on fresh copies distinguishes the banks. The matched marginal work and recoil readings alone cannot determine even the leading corrected response on this enlarged family.

The [independent enumeration](test_partner.py) uses native charged exchanges and exact rational arithmetic at the first recorded visibility. It checks all 24 words, both sign draws, all twelve placements and both impulse distributions. It separates the changing overlap by electric write. The subsequent acceleration inference uses the argument above. Run from the repository root with the research Python environment.

~~~sh
python -B -m pytest -q -p no:cacheprovider -W error model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/retarded/all_contacts/test_partner.py
~~~
