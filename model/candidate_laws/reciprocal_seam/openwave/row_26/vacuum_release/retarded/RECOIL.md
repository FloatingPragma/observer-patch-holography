# A release from rest with positive measured recoil

The six owners of the receiving hexagon can first measure how their packet responds to a phase impulse. They can then cancel its launch velocity on new copies **without using any acceleration data**. Under the conditions below the inverse recoil is positive in every direction, and the initial acceleration retains the [inverse-square coefficient](ASYMPTOTIC.md).

This is a second preparation and an analytic prediction. The [alternating triples](release/DESIGN.md) have zero nearest-neighbour coherence. Their velocity vanishes, but a linear phase imprint alone cannot give them a positive initial recoil derivative. Here the receiver uses a coherent positive sum on **all six** positions. All the terms connecting positions two steps apart have the same starting weights as for the triples.

## What the six owners measure

Use the same regular chart, source contact, charge compensation, minimum fields, local field records, common source schedule and release record $T$ as in the [retarded calculation](ASYMPTOTIC.md#the-measured-comparison). All six alternatives have amplitude modulus $1/\sqrt6$. Let $v_j$ be the developed owner coordinates relative to the receiving centre, and $b_j$ the six unit face directions. Each trial ends with one specified setting and keeps every outcome.

1. **Calibrate the receiver alone.** Let $V_j^0$ be the isolated receiver's minimum-field phase per field advance for placement $j$, including its compensators. The step convention is the [same one used for propagation](../band_drift/LIMIT.md#one-field-step-between-exchanges). Wait $T$ local comparisons with the matter parked. At each neighbouring pair $i,j$, measure dressed odd probability on fresh copies with terminal phase differences zero and $\pi/2$. For an isolated positive opening the **unconditional** odd probabilities are $(1-F_{1,ij}\cos\delta_{ij})/6$ and $(1-F_{1,ij}\sin\delta_{ij})/6$, where $\delta_{ij}=T(V_j^0-V_i^0)$ and $F_{1,ij}>0$ is the single-hop visibility. A tag elsewhere leaves two identical upper singles on this seam. Their swap is quiet. Thus $1-6P_{\rm odd}$ gives the two quadratures. The reconstructed phase differences must sum to zero modulo $2\pi$ around the loop. Store $\eta_j=T V_j^0$ modulo a common phase. No absolute phase or independent launch epoch is needed.
2. **Prepare at release.** Repeat with the source present and apply $e^{i\eta_j}$ on the alternative with the tag at $j$. This cancels the isolated wait phase. The phase operation on the parked tag commutes with the preceding source operations and field waits. It can be applied just before release. Add a second local phase $e^{ik\cdot v_j}$ on that alternative. Use this common two-component setting $k$ to put the probe at rest. Both sets of phases are commissioned controls.
3. **Determine the velocity and recoil.** Call the sum of the six terminal odd probabilities $W(k)$. Use fresh trials for each seam and kick. Other contacts add a $k$-independent mean to the release work. One hop outside the six positions has no interfering opening partner. All load and field terms diagonal in the tag location also contribute no $k$ dependence. Thus, with the unit-gap hand and $X$ the tag position, the velocity and inverse recoil tensor satisfy
$$
 V(k)=\nabla_k W(k)=\langle i[H_{\rm release},X]\rangle_k,\qquad
 M(k)=\nabla_k^2 W(k).
$$
Indeed the kick conjugates the generator by $e^{ik\cdot X}$ on the input. Position is measured in face pitches, $k$ in phase radians per pitch and velocity in pitches per exposure. An eigenvalue of $M$ is a velocity derivative per unit wave number. Its reciprocal is an inertia in the phase and exchange-hand calibration. A rest energy and a conversion to physical momentum require independent identifications.

There is an exact finite kick measurement. Each directed edge step $d_e=v_j-v_{j-1}$ has length $1/\sqrt3$ and $b_i\cdot d_e$ is $0$ or $\pm1/2$. For any incoming field correlations the function $W(k+\lambda b_i)$ therefore has the form $C+A\cos(\lambda/2)+D\sin(\lambda/2)$. Consequently

$$
 b_i\cdot V(k)=\frac{W(k+\pi b_i)-W(k-\pi b_i)}4,\qquad
 h_i=b_i^\top M(k)b_i=\frac{W(k+2\pi b_i)-W(k)}8 .
$$

For $b_0=(1,0)$ and the next two directions at $60^\circ$ and $120^\circ$, $V=(2/3)\sum_{i=0}^2 b_i(b_i\cdot V)$, and
$$
 M_{xx}=h_0,\quad M_{xy}=(h_1-h_2)/\sqrt3,\quad
 M_{yy}=[2(h_1+h_2)-h_0]/3.
$$
No infinitesimal input pulse is needed to measure the derivative. An error at most $\delta$ per **sum** $W$ gives errors at most $\delta/2$ per projected velocity and $\delta/4$ per $h_i$. The resulting vector and operator norm errors are each at most $\delta$ by the displayed reconstruction and the maximum absolute row-sum bound. A measured smallest eigenvalue exceeding $\delta$ certifies positive recoil. This assumes the stated phase and position calibration. It does not include errors in either.

Use the same small-root rule separately for each source preparation. If averaging source placements first, take the same average in the velocity, recoil and subsequent acceleration tests. This establishes rest of the mean over the placement lottery. To require rest at each placement instead, calibrate each separately. The probe owners identify $V(k)=0$ from the work readings, then repeat the preparation with that kick and release all probe contacts. No subsequent kick is made. The acceleration comparison uses the tag positions at the end of a short exposure. Fitting the kick to these positions would lose the independence of the test.

## Why a small rest setting exists

For a single or double probe hop from $i$ to $j$ let $d=v_j-v_i$, and take $v_0,J$ from the four joint minimum phases in [section 1](ASYMPTOTIC.md#1-reduce-the-two-local-records-to-a-causal-kernel). Here $v_0$ in a phase formula is the scalar detuning, distinct from the vector coordinate of owner zero. Write

$$
 \beta_{ij}(k)=2Tv_0-(\eta_j-\eta_i)-k\cdot d .
$$

At zero source rate the high and low inputs give identical readings. Tracing over the two source orders contributes a factor $\cos(2TJ)$. The real normalized visibility for the hop is $F_{ij}\cos(2TJ)\cos\beta_{ij}(k)$. For the one-hop rim sum this gives
$$
 W(0,k)=\mathrm{const}-\frac16\sum_e F_{1,e}\cos(2TJ_e)\cos\beta_e(k),
\quad
 M(0,k)=\frac16\sum_e F_{1,e}\cos(2TJ_e)\cos\beta_e(k)\, d_e d_e^\top .
$$
The first argument now denotes source rate $\epsilon$. For both hop lengths the remaining phase difference at $k=0$ comes only from coupling to the **mean** source charge, which has zero dipole. The longitudinal estimate in [section 3](ASYMPTOTIC.md#3-why-a-smooth-finite-window-keeps-the-continuum-coefficient) gives $\beta_{ij}(0)=O(R^{-2})$ modulo $2\pi$ because $T=O(R)$ and the interaction difference is $O(R^{-3})$. Also $2TJ_e=O(R^{-1})$. These estimates hold on the [finite-sphere sequence](ASYMPTOTIC.md#6-a-finite-sphere-sequence) as well. The isolated one-hop phase itself may be large. This is why the separate receiver calibration matters.

Since $\sum_e d_e d_e^\top=I$, we have $M(0,0)\to F_1 I/6$ with $F_1>0$, the planar one-hop visibility. Also $V(0,0)=O(R^{-2})$. The flat inverse inertia is measured by the preceding finite kick test. The following bounds give a finite neighbourhood in which the two rest settings are unique.

* Set $P=T+1$, $f_*=\min_e F_{1,e}$ and $\mu=f_*/48$. Require $|\beta_e(0)|\le1/4$, $|2TJ_e|\le\pi/3$ on all one-hop seams and $\|V(0,0)\|<\mu/4$. Phases in the first bound use their small representatives. These sufficient conditions hold at large enough separation. The two phase conditions can alternatively be replaced by direct measurement of the complex nearest-neighbour visibilities at zero source rate. It suffices that each visibility before the $k$ kick is at least $f_*/2$ in modulus with argument at most $1/4$ in absolute value.
* On $\|k\|\le1$ the formula gives $M(0,k)\succeq 2\mu I$ because each cosine is at least $1/2$. For the product of the $P$ slots $\|\partial_\epsilon U\|\le P$, $\|\partial_\epsilon^2 U\|\le P^2$ by [the source-gate bound](ASYMPTOTIC.md#7-finite-nonzero-exposure). The operator for each directional derivative of order $m=1,2,3$ of the kicked work has norm at most $3(1/\sqrt3)^m$. Each of six rim interchanges contributes at most one half times $|d_e|^m$. These bounds apply to mixed unit directions as well.
* Hence for $|\epsilon|\le\mu/(8\sqrt3 P)$ one has $\|M(\epsilon,k)-M(0,k)\|\le2P|\epsilon|$ and $\|V(\epsilon,0)-V(0,0)\|\le2\sqrt3 P|\epsilon|$. The Hessian is at least $\mu I$ on the ball and $\|V(\epsilon,0)\|\le\mu/2$. The derivative of the work points outwards on the unit sphere. Strong convexity gives one interior minimizer $k(\epsilon)$, with $V(\epsilon,k(\epsilon))=0$ and $\|k(\epsilon)\|\le\|V(\epsilon,0)\|/\mu$. In particular $k(0)=O(R^{-2})$. The implicit function theorem gives a smooth branch. No uniqueness outside this ball is asserted.

For measured work sums the same lower curvature bound gives a direct tolerance. A kick in the ball whose measured velocity norm is at most $d$ lies within $(d+\delta)/\mu$ of the true rest setting, conditional on the curvature check. This statement alone need not resolve a small acceleration difference.

## Why cancelling velocity preserves the leading acceleration

Let $A(\epsilon,k)$ denote the vector initial acceleration for one sign. For fixed $k=k(0)$, the double-hop calculation in [sections 1–5](ASYMPTOTIC.md) applies with $\beta_{ij}(k)$ in place of $2Tv_0$. Indeed $|\beta_{ij}(k(0))|=O(R^{-2})$, and the source phase $\alpha=2su_0$ is $O(R^{-1})$ uniformly for the relevant slots. The opposite signs of a single hop do not add an acceleration term. The diagonal release work is constant, and a distinct two-hop pair with both endpoints on the ring lies in one triple. The initial position double commutator therefore has precisely the same six corner weights as in the alternating-triple calculation.

One must also bound the effect of changing $k$ as the source rate changes. At zero source rate the acceleration is a sum of $v_j/12$ times the real **double-hop** visibilities. Differentiating their cosines gives
$$
 \|\partial_k A(0,k(0))\|\le
 \frac{1}{2\sqrt3}\max_{\text{two hops}}|\sin\beta_{ij}(k(0))|=O(R^{-2}).
$$
The length of the chord joining the two endpoint owners is one. To determine $k'(0)$ differentiate the one-hop odd response with respect to $k$. Each slot contributes to $\partial_\epsilon V$ a bounded weight times an owner step times

$$
 \cos\alpha\,\sin\beta_{ij}(k(0))\,\operatorname{Im}\cosh(qpH_{uv})
 -
 \sin\alpha\,\cos\beta_{ij}(k(0))\,\operatorname{Im}\sinh(qpH_{uv}).
$$

Here $H_{uv}$ uses the one-hop probe write. The [uniform bound](ASYMPTOTIC.md#2-uniform-bound-on-the-regular-lattice) is $O(R^{-1/2})$ in the window. The causal cutoff applies also to the derivative because both imaginary parts vanish before the pilot arrives. The two terms per slot are respectively $O(R^{-3})$ and $O(R^{-3/2})$. There are $O(R)$ slots. Thus
$$
 \partial_\epsilon V(0,k(0))=O(R^{-1/2}),\qquad
 k'(0)=-M(0,k(0))^{-1}\partial_\epsilon V(0,k(0))=O(R^{-1/2}).
$$
This argument requires no cancellation between source settings. The rest correction to the acceleration derivative is $O(R^{-5/2})$ for **each** sign. The six-direction mean of the high-minus-low derivative at the calibrated rest settings retains
$$
 -\Delta E_A F_2 q^2p^2\,\frac{\pi K^2}{128c}\frac{N}{R^2}+o(R^{-2}).
$$

## A finite intensity and a control

For the rest-adjusted branch the earlier fixed-kick remainder needs extra terms. Uniformly in the neighbourhood above put
$$
 C_1=\frac{2\sqrt3}{\mu},\qquad
 C_2=\frac{4\sqrt3+4C_1+C_1^2/\sqrt3}{\mu}.
$$
The same product bounds give $\|k'\|\le C_1 P$ and $\|k''\|\le C_2 P^2$ by differentiating $V(\epsilon,k(\epsilon))=0$ twice. In the second derivative the bounds on $V_{\epsilon\epsilon},V_{\epsilon k},V_{kk}$ are $4\sqrt3 P^2,2P,1/\sqrt3$. The acceleration operator and its first two kick derivatives have norm at most one by the corner bound in [section 7](ASYMPTOTIC.md#7-finite-nonzero-exposure), since a corner chord has length one. Thus the second derivative of each adjusted acceleration has norm at most $(4+4C_1+C_1^2+C_2)P^2$. Taking the difference between signs cancels the factor one half in Taylor's bound. For the difference divided by $\epsilon$ the error from the zero-rate derivative is at most $(4+4C_1+C_1^2+C_2)P^2|\epsilon|$. The common choice $\epsilon=o(B^{-4})$ in the stated band again leaves an $o(R^{-2})$ error. Uncertainty in independently determined rest kicks adds at most the sum of their norm errors to the unnormalized contrast.

The matched-work colour control leaves both the receiver's current and its response to a phase kick identical across the two signs. The rest rule therefore selects the same kick and gives zero acceleration contrast. With the charge-writing source, by contrast, one has an independently measurable positive recoil derivative and a signed acceleration difference. These statements concern the prepared tag and its chart. They do not identify the total inertial mass of the tag and compensators, a relativistic rest mass, a charge-independent coupling or a proper gravitational acceleration. The [numerical test](release/inertia.py) below concerns the four-position variant and uses simulated means.

## Give the source its own tag recoil test

Use the same four occupied source sites as in [the release calculation](ASYMPTOTIC.md#the-measured-comparison). Denote them by $C,B,A,D$ in path order, with $B,A$ the active edge. For the second placement interchange the names of the two outside sites as needed to maintain that order. Central inversion about the edge midpoint interchanges $B,A$ and $C,D$. Give the three colours the symmetric sum over their orders. The lower tag may occupy any one of the four sites. On this basis prepare

$$
 \tfrac12(1,1,s,s),\qquad s=\pm1,\qquad
 \Pr(s=1)=(1+h)/2.
$$

Use $h=-1/4,-1/8,0$. Each pure sign trial has the same probabilities at all four locations. The sign mixture fixes the coherence across the middle edge. Each joint material word still has its own minimum field and c5 vacuum.

**Calibrate before the source experiment.** On separate copies measure all three source parities. To measure tag recoil, give the lower a linear phase and release the three internal contacts at the same gain. The exterior contacts can also be opened for the initial current if they have no opening coherence with the four positions. Write $u=A-B$ and $d=B-C=D-A$ for the developed displacements and $F_A$ for the one-hop visibility of a lower exchanging with a colour, with electric write of magnitude four. On the regular chart all three have the same visibility. The opening work on these three contacts and the zero-kick derivative of the lower's initial velocity are
$$
 W_h(k)=\frac{3-F_A[2\cos(k\cdot d)+h\cos(k\cdot u)]}{4},
 \qquad M_h=\frac{F_A}{4}(2dd^\top+h uu^\top).
$$
Indeed each edge has the lower at one of its ends with probability $1/2$. Otherwise its exchange acts quietly on the symmetric colours. The two outside coherences are fixed and the middle one has sign mean $h$. The same finite impulses and the same two-dimensional reconstruction above measure this tensor. The work difference from $h=0$ comes entirely from the active contact and equals $-F_A h/4$.

The recoil assertion depends on the actual averaging procedure.

* For a single oriented chain and negative $h$ the tensor is indefinite. At $h=0$ it has rank one. Only opening $A,B$ also fails to give a positive two-dimensional response.
* For a fixed active edge average its two outer placements with equal weights. The two choices of $d$ make opposite angles of $60^\circ$ with $u$ up to orientation, and $|d|^2=|u|^2=1/3$. The eigenvalues parallel and perpendicular to the active edge are $F_A(1/2+h)/12$ and $F_A/8$. Both are positive at all three specified settings.
* Averaging the placements and the six edge choices gives $F_A(2+h)I/24$. This is the derivative of the average velocity following the same impulse. The average is taken before inversion.

**Use the same opening for the field and release experiment.** Only the middle contact now exchanges during the source schedule. For placements of the tag at $C,D$ the two middle colours exchange quietly. These sectors have no terminal material overlap with the orders in which the lower occupies one of $A,B$. Therefore the only part changing with $h$ in the probe response is the $B,A$ coherence. In [section 1 of the retarded proof](ASYMPTOTIC.md#1-reduce-the-two-local-records-to-a-causal-kernel) use $x_A=hF_A/2$ and $\Delta E_A=-F_A\Delta h/4$. This preserves the same coefficient per measured work difference. No new angular factor is required.

The probe's zero-rate complex visibility now averages the two occupied pairs. For each hop it is
$$
 \frac{F_{ij}}2\left[
  \cos(2TJ)e^{-i\beta_{ij}(k)}
  +\cos(2TJ')e^{-i\beta'_{ij}(k)}\right].
$$
The primed coefficients come from the source orders with the tag at $C,D$. The mean source charge in either pair has zero dipole. Both residual phases at zero kick are $O(R^{-2})$, and both $TJ$ and $TJ'$ are $O(R^{-1})$. All the rest and curvature estimates above hold with the same sufficient bounds imposed on both pairs. The compact neutral source is stationary in sharp position probabilities at zero rate. No assertion of stationarity of a freely translating massive body is needed for the first derivative.

[The regular-chart replay](release/inertia.py) takes the mean over all twelve source settings before solving for rest. It labels the order with the lower at the **first** endpoint as positive. With those sector labels $\beta_{\rm code}=2Tv_0+k\cdot d$ after isolated calibration. It stores the conjugate quadrature $e^{+i\beta_{\rm code}}$ so that a kick increments its argument by $k\cdot d$. The real visibility is unchanged. The replay evaluates the work sums at four kicks per axis, solves for the zero-rate kick, and uses the measured Hessian to propagate the first derivative of the kick into the acceleration.

In the [simulated means](release/recoil.json) for seven displacements at each of $T=334,392$, the largest absolute projected velocity reconstructed from the work sums was below $10^{-15}$ and the smallest eigenvalue exceeded $0.1629$. The inward derivative divided by the predicted leading term ranged from $0.9956$ to $1.0028$ with the limits rounded outwards. The velocity residual is numerical precision. This calculation uses the regular mesh and does not estimate trial noise or validate a physical clock.

**Which mass does this identify?** The response tracks the work change. At the two nonzero settings relative to zero these changes are $F_A/16$ and $F_A/32$. Reciprocating the isotropic velocity derivatives instead gives lower-tag inertias $24/[F_A(2+h)]$. Their increments over the zero setting are $12/(7F_A)$ and $4/(5F_A)$, respectively. The ratios of changes are $2$ for work and $15/7$ for this recoil convention. Moving a tag among fixed holders is a different measurement from translating a complete body. One universal identification of either tag inertia or this internal work with gravitational mass does not follow.
