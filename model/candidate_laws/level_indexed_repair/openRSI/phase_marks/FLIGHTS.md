# Can two free probes measure the normalized tide from pilot phases alone?

**2a and 2b · Conditional inverse for review.** In the plane-pulse extension of [the experiment near 19](https://github.com/FloatingPragma/observer-patch-holography/blob/d4bdb2f6a389a687fd4ed148391bbcf7e000736f/model/candidate_laws/level_indexed_repair/experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/FIT.md), two free probes can use **six alternating flights** to identify the constant normalized tidal strength, then predict a seventh arrival. They need no reading of elapsed proper time, launch speed or bearing. With one reciprocal phase coincidence, three flight intervals suffice. The [worked examples](flights.py) are synthetic. The repair records have yet to establish this apparatus or the predicted flights.

[Free-clock comparison](FREE.md) · [Measured books](FIVE.md) · [Rational checks](flights.py)

## What B and C record

B and C pass through one launch event. Each sets its unwrapped pilot phase label there to zero. B sends a light flash to C and records the **actual emission** phase $u_1>0$. C records the **first arrival** phase $t_1>u_1$. C then sends back at $u_2\ge t_1$. Continue in alternating directions. Compare the paired phase labels later using the identities of the flashes. Either probe may wait as long as it likes between receipt and emission within the slab. No conversion from one probe's elapsed time to the other's is used.

The proposed apparatus must identify the same pilot wavefronts in radians, record actual emission and arrival without unknown shifts, and provide direct null travel. It must also release two freely moving test bodies that start together and have distinct transverse slopes in the proposed chart. Steering, changing medium, missed cycles and detector delays between an event and its recorded phase need independent controls. An unknown delay between a recorded receipt and the next recorded emission is harmless.

Use the [plane geometry](FREE.md#proof-on-the-proposed-geometry) throughout the trials, with one common conformal patch containing the probes and each unobstructed null path. Write
$$
 g=F(\phi)^{-2}(-2\,d\phi\,d\lambda+|dX|^2),\quad
 X\in\mathbb R^2,\quad F(0)=1,\quad F>0,\quad F''=pF .
$$
The phase $\phi$ increases along future timelike curves. A constant rescaling of $X,\lambda$ permits the stated normalization of $F$. For the inverse take $p\ge0$ constant throughout, allowing unknown initial slope $b=F'(0)$. The launch may be inside the slab. The proposed bright onset has $b=0$. The [curvature calculation](FREE.md#proof-on-the-proposed-geometry) gives
$$
 -\operatorname{tr}K/\omega^2=2p,\qquad \omega=d\phi/ds .
$$
Proper time $s$ is a variable of the description. Neither observer needs to measure it here. The further equation $2p=\kappa\rho z$ requires the proposed stress and Einstein coupling. Predicting $p$ from a **separate** reading of the phase response at 23 and the excess at 19 needs a calibration of the intensity associated with that preparation.

## One flight equation

Define the primitive $G(0)=0$, $G'=F^{-2}$. Translation symmetries in $\lambda$ and $X$, and timelike normalization, give each free probe $i$ constants $c_i=F^{-2}d\phi/ds_i>0$ and $P_i=dX_i/d\phi$. Taking $X=\lambda=0$ at launch,
$$
 X_i(\phi)=P_i\phi,\qquad
 2\lambda_i(\phi)=|P_i|^2\phi+c_i^{-2}G(\phi).
$$
Put $D=|P_C-P_B|^2>0$ and $A_i=c_i^{-2}/D$. For an emission from $i$ at $u$ and reception by $j$ at $t>u$, the null condition is $2(t-u)(\lambda_j(t)-\lambda_i(u))=|P_jt-P_i u|^2$. Expanding gives
$$
 \boxed{A_j G(t)-A_i G(u)=\frac{ut}{t-u}.} \tag{1}
$$
This derivation works even when $p$ varies. It also shows why two probes with identical transverse slope are outside this test. For a fixed emission the left side minus the right side increases strictly in $t$ from $-\infty$. Testing its sign at a later phase predicts whether the flash has arrived by then, with equality for a tie. A root beyond the stated slab is outside the prediction.

For $\beta=\sqrt p$ the candidates are explicitly
$$
 F(\phi)=\cosh(\beta\phi)+b\,\frac{\sinh(\beta\phi)}{\beta},
 \qquad
 G(\phi)=\frac{\sinh(\beta\phi)}{\beta F(\phi)} .
$$
At $\beta=0$ these mean $F=1+b\phi$ and $G=\phi/(1+b\phi)$. Use the same $p,b$ throughout. For a proposed pair, two flights in opposite directions determine $A_B,A_C$ by a linear system. Its determinant up to sign is $G(t_1)G(t_2)-G(u_1)G(u_2)>0$. Keep only positive solutions satisfying every remaining equation and the positivity of $F$. Such a fit gives actual free trajectories in the proposed patch if it accommodates the required paths. For example take $D=1$, $P_B=0$, $P_C=(1,0)$ and $c_i=1/\sqrt{A_i}$. The inverse below proves **at most one fit** for the listed parameters. It leaves the common position, frame and orientation conventions free.

## Three intervals with a check at the first emission

On the first wavefront $u_1$ let both probes emit to each other. If both receive on the same wavefront $t_1$, subtract the two equations (1). The result
$$
 (A_B-A_C)\bigl(G(t_1)+G(u_1)\bigr)=0
$$
forces $A_B=A_C=A$. This is a phase comparison replacing any presupposed equality of speeds. Count this pair as **one** interval. Add two more nonoverlapping flight intervals. Either direction is now allowed. The three values
$$
 (1/u_i-1/t_i)\,[G(t_i)-G(u_i)]
$$
must be equal to $1/A$. Comparing these three values eliminates $A$. The initial slope $b$ still enters $G$.

Suppose two fits $F,A$ and $\widetilde F,\widetilde A$ work. On each interval the integral of $A/F^2-\widetilde A/\widetilde F^2$ vanishes. Consequently $F/\widetilde F$ takes the same positive value at three distinct interior points. Its derivative has numerator
$$
 W=F'\widetilde F-F\widetilde F',\qquad
 W'=(p-\widetilde p)F\widetilde F .
$$
For unequal constants $p,\widetilde p$, $W$ is strictly monotone. For equal constants it is constant. Rolle's theorem therefore forces $W=0$ identically, and normalization gives the same $F$. Equation (1) fixes $A$. If the initial slope is independently fixed in both candidates, $W(0)=0$ and **two intervals** suffice.

## Six alternating flights with arbitrary launch velocities

No coincidence is assumed. Compare two candidate fits and put
$$
 J_i=A_iG-\widetilde A_i\widetilde G,\qquad D_0=J_B-J_C .
$$
For a flight $i\to j$ subtract (1) in the two fits to get $J_i(u)=J_j(t)$. Number the six flights starting at 1 with B sending first. Write $\alpha_l$ for the phase at the B endpoint of flight $l$, whether sending or receiving. Then
$$
 J_C(t_l)-J_C(u_l)=(-1)^{l-1}D_0(\alpha_l). \tag{2}
$$
The endpoints $\alpha_l$ are nondecreasing. Interior mean-value points on the successive flight intervals are strictly ordered.

Suppose $F,\widetilde F$ are different. By the Wronskian argument, any nonzero constant linear combination of $F^{-2},\widetilde F^{-2}$ has at most two zeros. Indeed a zero requires the ratio of the positive functions $F,\widetilde F$ to take a specified value. Thus $J_C'$ has at most two zeros. Also $D_0$ has at most two **positive** zeros unless identically zero, by applying the same argument to $D_0'$ and using $D_0(0)=0$. If $D_0$ is identically zero, (2) would already force six distinct zeros of $J_C'$.

Each adjacent pair of nonzero differences in (2) costs a zero. Either the signs at their interior mean-value points are opposite, giving a zero of $J_C'$ strictly between them, or the signs of $D_0$ are opposite, giving a zero strictly between their B endpoints. Zeros counted this way are distinct within each function. A consecutive block of $z$ vanishing differences gives $z$ distinct interior zeros of $J_C'$ and at least one positive zero of $D_0$. This covers the at most $z+1$ adjacent pairs touching that block without using any zeros already counted. The argument includes immediate replies that use a coincident B endpoint.

The five adjacent pairs therefore require at least five zeros across the two functions. Only four are available. This proves uniqueness of $F$ and hence of both $A_i$. If both candidates have the same initial slope, each zero budget falls to one and **four alternating flights** suffice. The seventh receipt, or the fifth with the extra slope information, can be withheld.

## A launch reading neither probe used in the fit

At the shared launch event, take the inner product of the two unit velocities using the slopes above. It gives their relative Lorentz factor $\Gamma$ and speed $v$. The pilot frequency ratio at launch also follows. If $\theta$ is the angle of C's velocity in B's frame relative to pilot propagation,
$$
 \Gamma=\frac{1+A_B+A_C}{2\sqrt{A_B A_C}},\quad
 v=\sqrt{1-\Gamma^{-2}},\quad
 \frac{\omega_C}{\omega_B}=\sqrt{\frac{A_B}{A_C}}
 =\Gamma(1-v\cos\theta).
$$
These are predictions for an independent comparison at launch, conditional on the same preparation. The flight data did not assume a measured velocity, transverse direction or frequency ratio.

## A worked prediction and controls

Use $F=\cosh(\phi/8)$ on $[0,8]$, $A_B=260$, $A_C=256$. The proposed normalized tide is $1/32$. Send at the integer pilot phases in the table, alternating from B. The exact synthetic receipts are the unique roots of (1), shown rounded **down** within $10^{-6}$. The first six identify this candidate even when $b$ is unknown.

| Emission | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Receipt | 1.073686 | 2.116737 | 3.237349 | 4.256331 | 5.453562 | 6.444910 | **7.771487** |

The withheld seventh receipt must occur after phase 7.771487 and before 7.771488. Other predictions are $v=\sqrt{1049}/517$ and $\cos\theta=-3/\sqrt{1049}$. For the reciprocal example take $A_B=A_C=256$ with the same $F$. The common first receipt and the next two receipts are 1.065038, 2.133435 and 3.208699 with the same rounding. The fourth prediction is between 4.294645 and 4.294646.

Run `python3 -IBS flights.py` here. The [check](flights.py) brackets the exponentials in $G=8\tanh(\phi/8)$ by a rational Taylor sum and a geometric tail. It tests the signs on both sides of each stated root, the flat control, the launch arithmetic and the finite sign count used in (2). It does not treat the rounded table as exact input.

**Flat acceleration.** An accelerating sponsor can reproduce the [single-clock dates](FREE.md#controls-that-matter-for-calibration) in flat space. With two inertial probes and the same affine pilot, $G(\phi)=\phi$, so (1) forces a constant ratio $t/u$ on each direction. The first and third ratio intervals above are disjoint. Accelerating the sponsor cannot change these free-probe contacts. A flat member with $p=0$ and $b\ne0$ can have varying ratios, but the full inverse also excludes that member on the exact example. If both probes may accelerate, the curved chart trajectories can be followed in flat space with the same light cones and phase tags. Free motion must be checked separately.

**Which parts of the pilot are calibrated?** The readings need a phase reference known to have the stipulated relation to the conformal chart. An arbitrary monotone change of phase would destroy identifiability. For example a flat equal-parameter pair has $t=2u$ when $A_B=A_C=2$. Space its emissions far enough apart that the successive pairs are disjoint. An increasing pilot relabelling can then map every endpoint to any given strictly ordered list of phase labels. A common linear change of phase units simply rescales $p$ as inverse phase squared. Use the same radians before comparing normalized tides.

There is even a smooth ambiguity with the launch slope. Set $\psi=\phi/(1+k\phi)$, with positive denominator on the patch. This preserves $1/u-1/t$. Taking $\widehat G(\psi)=G(\phi)$ gives $\widehat F(\psi)=F(\phi)/(1+k\phi)$ and $\widehat p(\psi)=p(\phi)(1+k\phi)^4$ by differentiation. A flat description stays flat with slope $b-k$. A nonzero constant profile generally becomes variable. This is why fixed phase calibration belongs among the premises.

**Variation inside the pulse.** The constant-profile condition matters. Add a small smooth bump to $G$ supported strictly inside $(7,8)$ and nonzero at the predicted seventh receipt. Set $\widetilde F=(\widetilde G')^{-1/2}$. For small enough amplitude $\widetilde G'>0$ and $\widetilde F''/\widetilde F>0$ by continuity on the compact interval. All six earlier flights are unchanged while the seventh prediction shifts. A weaker conclusion survives. If a smooth variable profile reproduces the training flights of a constant fit, its $F''/F$ must equal the fitted $p$ somewhere on their phase span from launch. Otherwise their difference has one strict sign, so the same Wronskian comparison would rule out the match.

**Finite uncertainty.** The uniqueness proof concerns exact observations. For a candidate fit the residual in (1), left minus right, increases with $t$ and decreases with $u$. With disjoint ordered error intervals for the two phase labels use the lowest $t$ and highest $u$ for its lower bound and the opposite corners for its upper bound. Retain only fits consistent with every pair and the shared event identities. Approximate coincidence alone cannot justify setting $A_B=A_C$. Finite resolution and uncertain launch or detector conditions require carrying all surviving predictions.
