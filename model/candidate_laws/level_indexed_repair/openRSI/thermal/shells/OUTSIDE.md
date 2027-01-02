# How much of a driven sign change must the source pay for?

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** At 23 a fixed detector alternates between receipt and issue. Even if an outside drive supplies part of each change, the sign records and one unread measurement comparison can force positive action inside the source. With certain signs and nonpositive mean change of the total energy under that comparison, the sharp threshold for the outside coupling budget is **$\pi\hbar/2$ per change**. No upper energy level is required.

For example, allow endpoint error $10^{-4}$ and outside coupling action $6\hbar/5$ per change on average. With the same nonpositive comparison the thirteen changes between receipts 5 and 10 at 19 require **more than $0.169\hbar$** of covered excitation action. The [books](INTERVAL_ACTION.md#four-tests-with-one-interval-each) establish the alternating signs and enclosing events. The energy comparison, coupling limit and physical coverage still need evidence.

[Driven control](DRIVEN_SIGN.md) · [Earlier outside bound](../../phase_marks/COVERAGE.md#a-stronger-bound-for-a-remote-interaction) · [Phase and energy measurements](../../phase_marks/PARITY_WORK.md) · [Rational check](outside.py)

## From the recorded signs to one integral

Use the [same 28 purchases](COMMON_WINDOW.md#one-question-in-every-preparation), command one at first clearance, shift and route zero, thresholds 113 and 118. Give 21 and 38 equal amounts of 40 or 60. For each amount and priority use the original trial, each of five later one-unit grants at 40 in separate trials, and the simultaneous one-unit addition at 10 in another trial. Test each preparation separately.

At 23 count completed nonempty updates from one after the purchase. Use the sign of the current entry at **every** end in a row. The [reader](interval_action.py) verifies the alternation and enclosures by matching the signed payments.

| Station | Enclosing receipts | Ends at 23 | Changes $k$ |
|---|---|---|---:|
| 19 | 5 to 10 | 25 to 38 | 13 |
| 19 | 5 to 11 | 25 to 43 | 18 |
| 40 | 4 to 9 | 17 to 36 | 19 |
| 40 | 4 to 10 | 17 to 40 | 23 |

Use one fixed binary projective measurement on reproducible copies stopped separately at those dates, with probability of error at most $\epsilon<1/2$ at each stop. In each gap write $P$ for the projector of the destination sign and $Q=I-P$. They exchange roles at successive stops. Let $p=\langle P\rangle$ on the uninterrupted evolution. It starts at most $\epsilon$ and ends at least $1-\epsilon$ in each gap. No monotonicity is required. A finer detector can use this test if its sign question has the specified projective implementation.

In 23's calibrated time units assume finite dimensional unitary evolution with an integrable generator $H(t)=A(t)+B(t)$. Include the relevant controls and environment. $A\ge0$ is the proposed covered excitation, with a fixed independently justified subtraction. $B$ contains all remaining terms, including interactions across the boundary. No positivity of $B$ is necessary. The measurement receives no date or answer key. The drive may be programmed.

For $C=A,B,H$ define

```math
 z_C=\langle PCQ\rangle,\qquad d_C=2\Im z_C,\qquad
 w_C=-2\Re z_C=\langle PCP+QCQ-C\rangle .
```

Thus $d_H=\hbar\dot p$. The reading $w_C$ compares mean energy $C$ just after the sign is measured with the answer ignored, against a sham at the same instant. Require the Lüders operation $P\rho P+Q\rho Q$ on the preparation. A fair random choice of identity or $Q-P$ gives this channel. An additional rotation inside a degenerate sign sector could change the energy while preserving both sign probabilities. Use identical histories up to the comparison and hold the same generator during readout. Bound switching and sampling errors. For a chosen row integrate over the union of its $k$ successive gaps, counting elapsed time once. A stop uniform in that measured duration on matched copies gives the mean difference. Multiply by total duration to get the integral. Equally weighting the gaps usually gives a different reading. A sign alone suffices for a nonpositive upper bound if the common gain is positive.

Use dimensionless units **per change**, dividing by $k\hbar$ throughout. Take an independently established budget $\eta\ge0$ and a finite upper limit $w$ on the unread comparison,

```math
 a=\frac{\int\langle A\rangle\,dt}{k\hbar},\qquad
 \frac{\int\lVert PBQ\rVert\,dt}{k\hbar}\le\eta,\qquad
 \frac{\int w_H\,dt}{k\hbar}\le w.
```

An alternative to bounding the operator norm is to bound the same integral with $\lVert PBQ\rVert$ replaced by $2|z_B|/b(p)$, where $b(p)=2\sqrt{p(1-p)}$ and the quotient is set to zero at either endpoint. This suffices below and is no greater by Cauchy–Schwarz. In principle $p$ can be read on copies and $2|z_B|=\sqrt{d_B^2+w_B^2}$ obtained by the [opposite quarter turns](../../phase_marks/PARITY_WORK.md#a-second-comparison-with-no-adjustable-scale) for $H$ and $A$, subtracting the two calibrated components before taking the norm. This alternative requires resolved readings at matched times and control of the ratio near the endpoints. Pooled signed contrasts cannot upper-bound that integral. Neither coupling test follows from the absence of an incoming payment.

## Total energy comparison

Write $D=[\epsilon,1-\epsilon]$ and $r=1-2\epsilon$. For any $0<q<2$ and $\beta>1$ define

```math
 s=\sqrt{2q-q^2},\qquad
 f(p)=\min\left\{s,\ q\sqrt{\beta^2/b(p)^2-1}\right\}.
```

Use $f=s$ where $b=0$. Then

```math
 \boxed{\displaystyle a\ge
 \int_D f(p)\,dp-qw-q\beta\eta .}
```

The supremum over the two parameters is the **infimum** of the covered action under the stated microscopic tests, for either coupling budget. The parameters are mathematical choices and require no new treatment. In particular for $w=0$ the infimum is positive exactly when

```math
 \eta<\Theta=\int_D\frac{dp}{b(p)}
 =\frac{\pi}{2}-2\arcsin\sqrt\epsilon .
```

**Proof of the lower bound.** Positivity of $A$ gives $\langle A\rangle+w_A\ge2|z_A|$ by Cauchy–Schwarz on the two projected parts. Since $f^2+(1-q)^2\le1$,

```math
 \langle A\rangle\ge f d_A-q w_A,\qquad
 f d_B-q w_B\le 2|z_B|\sqrt{f^2+q^2}\le q\beta\lVert PBQ\rVert.
```

Consequently $\langle A\rangle\ge f(p)\hbar\dot p-qw_H-q\beta\lVert PBQ\rVert$. In each gap the integral of $f(p)\dot p$ is at least $\int_D f$, by taking a primitive. This handles arbitrary reversals within a gap. Averaging proves the bound.

**Numerical test.** For $\epsilon=10^{-4}$, $\eta=6/5$, $w=0$ take $q=1/25$ and $\beta=3$. On $[\epsilon,1/2]$ the function $f$ decreases weakly. Use 1,024 equal subintervals, take each right endpoint value rounded down to a multiple of $10^{-9}$ and double the integral by symmetry. The resulting lower bound after subtracting $q\beta\eta$ is

```math
 \frac{6686385240733}{512000000000000}>0.013 .
```

The [integer square-root check](outside.py) uses no floating point. The price remains above $0.013$ even with a positive upper limit $w=0.001$, since this subtracts only $0.00004$. Apply these limits after including measurement and sampling uncertainty.

## If the meter reads the covered energy alone

Instead impose $\int w_A dt/(k\hbar)\le w$ with the same outside budget. In this case the exact infimum has a simpler form,

```math
 \boxed{\displaystyle a\ge \sqrt{w^2+d^2}-w,\qquad
 d=r-\sin(\min\{\eta,\Theta\}).}
```

For $\eta<\Theta$ put $c=\cos\eta$ and $g(p)=\min(1,c/b(p))$, using one at the endpoints. Then $|d_A|\ge g\hbar\dot p-c\lVert PBQ\rVert$. On the middle interval $[(1-\sin\eta)/2,(1+\sin\eta)/2]$ the integral of $1/b$ is $\eta$. Thus $\int_D g=d+c\eta$ and $\int |d_A| dt/(k\hbar)\ge d$. For $\eta\ge\Theta$ use the trivial bound zero. Integrating $\langle A\rangle+w_A\ge\sqrt{w_A^2+|d_A|^2}$ and using the triangle inequality gives the result since $\sqrt{u^2+d^2}-u$ decreases weakly with $u$.

## Sharp controls

The constructions reproduce the signs. They supply no service mechanism. In each gap use the same two levels, in the order start sign, destination sign. Increase $p$ from $\epsilon$ to $1-\epsilon$. Swapping the two projectors for the next gap then gives the required initial probability without resetting. The component phases at the start may be arbitrary. Rescaling the speed fits each prescribed positive duration.

**One segment.** On a compact subinterval of $0<p<1$ choose a phase $0<\phi(p)<\pi$ and positive speed $\dot p$. Give the generator entirely to $A$ or entirely to $B$. Use the [two-level construction](../../phase_marks/PARITY_WORK.md#why-the-work-comparison-matters),

```math
 H=\hbar\omega(I-|V_\phi\psi\rangle\langle V_\phi\psi|),
 \quad V_\phi=e^{-i\phi P},\quad
 \omega=\frac{\dot p}{2p(1-p)\sin\phi}.
```

Take amplitudes of magnitudes $\sqrt{1-p},\sqrt p$ with phase rates $-\omega p(1-\cos\phi)$ and $-\omega(1-p)(1-\cos\phi)$ respectively. Direct substitution in the evolution equation works even for varying $\phi$. All functions can be prescribed in advance. The costs in units of $\hbar$ are

```math
 \langle H\rangle\,dt/\hbar=\tan(\phi/2)\,dp,\quad
 w_H\,dt/\hbar=\cot\phi\,dp,\quad
 \|PHQ\|\,dt/\hbar=\frac{dp}{b(p)\sin\phi}.
```

Here $2|z_H|=b\lVert PHQ\rVert$. A real rotation with generator $\hbar\dot\alpha(I+\sigma_y)$, $\alpha=\arcsin\sqrt p$, gives zero unread work and coupling action $d\alpha=dp/b$ even at exact endpoints. Use the current component phases as basis phases.

**Covered meter.** For $\eta<\Theta$ let $B$ alone perform a real rotation on the middle interval above. Give both outer intervals to $A$ with $\cot\phi=w/d$. This attains the formula for interior endpoints. For $\eta\ge\Theta$ the outside rotation can make the entire change. If $w<0$, pause at $p=1/2$ and use $A$ proportional to the occupied ray projector there. Its unread change is minus half its mean, so choosing action $-2w$ per gap suffices. For $w\ge0$ no pause is needed.

**Total meter.** When $\eta=0$, use $A$ alone with $\cot\phi=w/r$. This gives $\sqrt{w^2+r^2}-w$, also the maximum of $rs-qw$. From now on let $\eta>0$. At each $0<q<2$ write $\lambda=q\beta$ and maximize

```math
 F(q)=\max_{\lambda>q}
 \left\{\int_D\min\left(s,\sqrt{\lambda^2/b^2-q^2}\right)dp-\lambda\eta\right\}.
```

With $I=\lbrace p\in D:b(p)>\beta\sqrt{q/2}\rbrace$, choose the unique $1<\beta<\sqrt{2/q}$ satisfying

```math
 \int_I\frac{\beta\,dp}{b\sqrt{\beta^2-b^2}}=\eta .
```

Indeed the left side decreases continuously from infinity to zero. At the lower limit the integrand develops a logarithmically divergent integral around $p=1/2$ since $1-b^2=(2p-1)^2$. The derivative with respect to $\lambda$ of the maximized expression before optimization is this integral minus $\eta$. The two pieces agree at the moving boundary. This proves the maximizing choice.

The maximizer is continuous in $q$ by the strict crossing. Differentiating at fixed $\lambda$ gives

```math
 F'(q)=|D\setminus I|\frac{1-q}{s}
             -\int_I\frac{b\,dp}{\sqrt{\beta^2-b^2}} .
```

For detail, at each interior maximizer the partial derivatives are continuous locally by dominated convergence, with the two pieces tied at most at two points. Bound the increment of $F$ by holding the old and new maximizing $\lambda$ fixed in turn. Both difference quotients converge to the displayed derivative.

Use $A$ alone off $I$ with $\cos\phi=1-q$ and $B$ alone on $I$ with $\cos\phi=-b/\beta$. The segment formulas give coupling budget $\eta$, unread work $F'(q)$ and equality in the pointwise lower bound. Thus an interior maximum of $F(q)-qw$ gives the required control since there $F'(q)=w$.

**Endpoints of the parameter search.** The inequalities

```math
 rs-\sqrt{2q}\,\eta\ \le F(q)\le rs-q\eta
```

follow by taking $\lambda=\sqrt{2q}$ for the lower bound and using $\lambda>q$ for the upper. They extend $F$ continuously to 0 and 2. The right endpoint cannot maximize $F-qw$ for finite $w$, since the positive square-root term beats all linear changes near 2. The left endpoint gives zero. To decide when a positive price exists, put

```math
 w_0=\sup_{\beta>1}\left\{
 \int_D\sqrt{\beta^2/b^2-1}\,dp-\beta\eta\right\}.
```

This is $\sup_{0<q<2} F(q)/q$ because for fixed $\beta$ the cap $s/q$ rises to infinity as $q$ decreases to zero. The integrand before subtracting the budget lies between $\beta/b-1/\beta$ and $\beta/b$. Therefore $w_0=+\infty$ for $\eta<\Theta$ and $w_0=0$ for $\eta=\Theta$. For $\eta>\Theta$ it is finite and strictly negative. For $w<w_0$ the optimum is positive and interior. For $w\ge w_0$ it is zero. In the latter case approach $w_0$ by smaller work limits. Their optimal prices converge to zero because the supremum of the lower bounds is Lipschitz in $w$ with constant two. This proves the full infimum statement, including negative work limits.

**Exact signs.** At $\epsilon=0$ the phase construction can have singular frequencies. For each fixed interior choice in the optimization the outer segments belong to $A$ and have positive length. Trim them at $p=\gamma$ and $1-\gamma$ for sufficiently small $\gamma>0$. Complete the missing pieces by real rotations paid by $A$. They cost $2\arcsin\sqrt\gamma$ together, with zero unread work and no outside cost. The change in the work integral tends to zero. Start with a slightly tighter work limit to keep the original inequality, then remove that slack by the Lipschitz bound, which holds for the covered-meter formula too. The all-outside rotation and any midpoint pause are regular already. These controls prove infima without an upper bound on available excitation. Individual approximations can use bounded generators.

## What an endpoint can infer

The two observer descriptions must agree on the same measured operation. Let $a_{\rm low}$ be any certified lower bound above and $V_i$ the measured enclosing duration on station $i$'s clock for one row. Under the [static source and geometry assumptions](INTERVAL_ACTION.md#from-a-local-reading-to-a-source-bound) require independently that the excitation **assigned to $A$** on the uninterrupted trial is covered by the source density in an active region $\mathcal D$ between those station slices,

```math
 k\hbar a_{\rm low}\le\int\langle A\rangle\,dt
 \le\int_{\mathcal D}\rho\,d\mathrm{Vol}_4
 \le V_i\,\frac{M}{G F_i}.
```

Here $M$ is the exterior mass length and $F_i$ the radial factor at the station. Use $k a_{\rm low}/\pi$ in place of the autonomous action constant in that row's [release test](TWO_FALLS.md#the-prediction). Keep the same preparation, calibrated units, survey and stationary domain, and withhold the releases. Bounding the influence of $B$ on the bit does not prove that an outside controller is compatible with the assumed vacuum band, or that the operator $A$ is weighed by that geometry. The microscopic account of the readings and the macroscopic account of the release can be tested on this shared energy comparison without requiring a single theory for both.

Run `python3 -IBS outside.py` here. This checks the recorded signs and enclosures, the rational certificate and algebraic samples of the sharp controls. No phase, coupling, duration, source or gravity reading has been supplied by the replay.
