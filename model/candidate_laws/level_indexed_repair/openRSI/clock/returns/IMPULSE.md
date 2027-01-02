# What should an accelerometer at 8 record?

**2a and 2b · OW-27 · Level-indexed repair v0.1, bounded Level 202, opening 1486.** Suppose each signed entry takes one equal unit of proper time locally. The units at 8 and 19 can differ. On **each of 992 settings**, in the nondecreasing plane below with 19 supported, an accelerometer carried by 8 must accumulate **more than 99** in units with light speed one between its first and last replies to 19. This is integrated magnitude including any kicks. It allows any starting velocity, bearing, causal propagation and nonnegative registration delays.

That large prediction tests a clock choice. The books establish the counts. They do not establish equal elapsed times, the plane or any acceleration. With variable durations the very same comparisons let 8 be supported. We find the **sharp amount of clock variation** needed on these contacts. A [different timing of batches](STAR.md) even lets a supported and a freely falling 8 agree on all eight registered books.

## Which transfers to compare

Use the [matched payments](DEADLINES.md#which-events-provide-the-deadlines). Label 19's payments to 8 by triples $1,\ldots,200$. At 19 denote the issue by $A_i$ and at 8 the registration by $R_i$. If 8 answers 19 on this intake, denote the reply issue by $B_i$ at 8 and registration by $T_i$ at 19. These letters denote events or proper readings on the indicated clock. They carry no common origin.

Take consecutive **reply** indices $i<k$. Use the return $B_i\to T_i$ and 19's very next payment $A_{i+1}\to R_{i+1}$, whether or not it earns a reply. Then use the round trip $A_k\to R_k$, $B_k\to T_k$. When $k=i+1$ the outward payment is the one just used.

The two comparisons use the following positive intervals. Counts include every signed entry strictly after the first endpoint through the last one.

| Span | Entry count |
|---|---:|
| $A_{i+1}-T_i$ at 19 | 3 |
| $R_{i+1}-B_i$ at 8 | $g_i$ |
| $T_k-A_k$ at 19 | 1 |
| $B_k-R_k$ at 8 | $d_k$ |

On the twenty successive comparisons from reply 160 through reply 200 in steps of two, $Q_i=3d_k/g_i$ alternates. The [reader](impulse.py) finds the following first two values, repeated ten times.

| Settings | First | Second |
|---:|---:|---:|
| 352 | 9 | 3/2 |
| 352 | 6 | 3 |
| 144 | 3/2 | 9 |
| 144 | 3 | 6 |

Thus on the proposed clocks **one of the first two windows alone costs at least $\log 6$**. The count pattern was found retrospectively. Reserve the accelerometer reading for a separate measurement.

## From causal comparisons to a change of velocity

Use the plane $ds^2=F(u)^{-2}(-du\,dv+dx^2+dy^2)$ with positive, continuously differentiable, nondecreasing F and future u and v nondecreasing. For the source calculation take piecewise continuous second derivatives. Use $S'=1/F$ and $J'=1/F^2$. Observer 19 stays at fixed spatial coordinates, so $d\tau_{19}=dS$. Write $F(A)$ for F at an event on 19. Observer 8 follows one future timelike path. We need only that each matched issue can influence the corresponding registration through this region.

Put $p=dJ/d\tau_8>0$. On 19 the same J advances at rate $1/F$ per proper unit. Causality encloses the span from $T_i$ to $A_{i+1}$ within that from $B_i$ to $R_{i+1}$ in J. In the later comparison the inclusion is reversed. Consequently the two averages of p satisfy

$$
 \overline p_{B_i,R_{i+1}}\ge
 \frac{A_{i+1}-T_i}{(R_{i+1}-B_i) F(A_{i+1})},\qquad
 \overline p_{R_k,B_k}\le
 \frac{T_k-A_k}{(B_k-R_k)F(A_k)} .
$$

These equations use proper durations in common units. In **their ratio** the conversion cancels. The early and late intervals are ordered on 8 because $R_{i+1}\le R_k$. Let $K_j$ be the largest duration between adjacent signed entries at j divided by the smallest, assuming every gap is positive. The early mean divided by the late mean is at least

$$
 C_i=\frac{Q_i}{K_{19}K_8}\frac{F(A_k)}{F(A_{i+1})}.
$$

For a freely falling 8 the quantity p is constant, even with transverse velocity. For a supported 8 at fixed spatial coordinates $p=1/F$ and $dS/d\tau_8=1$. In the supported case repeat the inclusions directly in S to get $Q_i\le K_{19}K_8$.

For general motion write U for the unit velocity, a for the proper acceleration and $V=\partial_v$. Since the metric is independent of v, V is a null Killing vector. In particular $p=-2V\cdot U$ and $dp/d\tau_8=-2V\cdot a$. In the rest frame of 8 the spatial length of V is $-V\cdot U$ and a is spatial. Thus

$$
 \left|\frac{d\log p}{d\tau_8}\right|\le |a|.
$$

Allow piecewise smooth motion with finitely many kicks. A change from $U_-$ to $U_+$ costs the relative rapidity $\operatorname{arcosh}(-U_-\cdot U_+)$. This bounds the absolute log change in p because a boost of rapidity h multiplies the energy of a null vector by a factor between $e^{-h}$ and $e^h$.

Some earlier value of p must be at least its early mean and some later value at most its late mean, or take limiting values. Hence over the open interval between consecutive reply issues the integral of $|a|$ plus interior kick costs is at least $\max(0,\log C_i)$. These windows are disjoint, so no kick is charged twice.

For equal local ticks the [exact product](impulse.py) of $\max(1,Q_i)$ over all 100 or 101 windows exceeds $(68/25)^{99}>e^{99}$ in **every** setting. At least 97 windows per book have $Q_i>1$. In ordinary units the smooth contribution is the integral of the accelerometer magnitude over proper time divided by light speed.

## What a measured source would add

On the [positive branch](DEADLINES.md#what-an-independent-field-measurement-can-predict), $q=\log F$ on 19 satisfies $\ddot q=G(U_{19},U_{19})/2$. A lower bound $\beta$ on $\dot q$ over $[A_{i+1},A_k]$ adds at least $\beta(A_k-A_{i+1})$ to $\log C_i$ relative to a constant profile. Obtain such a bound from early flatness, nonnegative G throughout and disjoint earlier bins with lower stress bounds $T_j$ and independent response errors $\delta_j$ as in the [finite residual test](RADAR.md#the-independent-source-prediction). Use

$$
 \beta=\frac12\sum_j \Delta\tau_j\,\max(0,\kappa T_j-\delta_j).
$$

The field, coupling, residual and durations must be calibrated on the same history. A bound on the pulse measured before payment 161 would already strengthen the prediction on the twenty late comparisons. A signed count alone gives no stress or value of $\beta$.

**A second test using both sides of each gap.** Assume equal local ticks and convex nondecreasing q, as for the nonnegative branch from early flatness. Starting at 8's **registration that generates its first reply**, ending at its last reply issue, the integrated magnitude must exceed **197**. This longer interval includes the turnaround before the first reply.

In units of 19's step, write $A_k=A_i+h$ where $h\ge4$. Put
$$
 L_j=\int_{A_i+j}^{A_i+j+1}e^{-q(t)}\,dt.
$$
These increments of J are nonincreasing and log-concave. Indeed $L_{j+1}/L_j$ averages the nonincreasing function $e^{q(t)-q(t+1)}$ over the j-th interval with positive weights $e^{-q(t)}$. Hence by the arithmetic and geometric mean inequality and the chord between 0 and 4 in $\log L$,

$$
 L_1+L_2+L_3\ge 3(L_1L_2L_3)^{1/3}\ge3\sqrt{L_0L_4}\ge3\sqrt{L_0L_h}.
$$

Choose one low value of p in each turnaround $R_i$ to $B_i$, no larger than the average there. Choose one high value between $B_i$ and $R_{i+1}$ no smaller than that average. Use interior points or limits. By the same J inclusions, the square of the high value divided by the two adjacent low values is at least
$$
 \left(\frac{L_1+L_2+L_3}{g_i}\right)^2
 \frac{d_i d_k}{L_0L_h}\ge \frac{9 d_i d_k}{g_i^2}.
$$

The log variation through those three values is at least the log of this ratio, even if one change points the other way. Use the same low point for adjoining windows. The intervals of variation meet only at the chosen points. The replay checks every factor is at least $9/8$ and every book's product exceeds $(68/25)^{197}$. This gives the second test. The two bounds overlap and cannot be added.

## How much variation would save free motion?

Let $D=\max d_i$ in one book. The replay finds a gap $g_i=1$ followed by a turnaround $d_k=D$ in **every** book. The earlier and later mean comparisons apply even if the replies are not consecutive. Thus $K_{19}K_8\ge3D$ for free 8 or supported 8. No acceleration assumption on a third site is needed.

| D | Settings | Minimum product |
|---:|---:|---:|
| 2 | 368 | 6 |
| 3 | 592 | 9 |
| 4 | 32 | 12 |

This is sharp for the **two books with only their mutual payment constraints**, allowing instantaneous contact at a common position. Here is a construction. Work in a flat blank with both sites at rest. List all their mutual contacts, each once, in the shared order. At contact l write $x_l,y_l$ for the signed entry numbers on 19 and 8, respectively. Both lists increase strictly, as the [reader](impulse.py) checks. Let $Z_l$ be the difference between the two dates, 19 minus 8. It must be nonpositive on a payment from 19 and nonnegative in reverse.

Choose durations in $[1,D]$ at 19 and $[1,3]$ at 8. Each increment of Z independently ranges over
$$
 [\Delta x-3\Delta y,\ D\Delta x-\Delta y].
$$
Start with arbitrary relative origin. Add each interval to the reachable interval of Z and intersect with the sign condition at the next contact. The reader finds a nonempty interval throughout, chooses dates backwards, and checks both clocks' duration bounds separately. Intermediate entries can divide each duration equally. Time left between issue and registration is a causal wait.

Equivalently, any lower endpoint comes from some earlier reverse contact with lower bound zero, and any upper endpoint from some earlier forward contact with upper bound zero. A failure on a forward contact therefore requires a preceding reverse contact with $\Delta x>3\Delta y$. A failure on a reverse contact requires a preceding forward contact with $D\Delta x<\Delta y$. The replay also excludes these inequalities directly. For any allowed spreads with product at least $3D$ take durations in $[1,K_{19}]$ and $[z,zK_8]$ for $3/K_8\le z\le K_{19}/D$. The same pair tests suffice. Strict product slack permits both inequalities on z to be strict, hence a small positive travel time by finiteness. At equality the flat construction uses coincidence. With strictly positive travel times in the flat supported comparison the threshold is an infimum.

## Control with equal ticks

Uniform entry durations really can fit these mutual payments if 8 accelerates. Put 19 at rest in a flat blank and use one proper unit per entry there. At each contact put 8 a quarter unit away at the same fixed spatial point, a quarter unit **later** on a forward payment and a quarter **earlier** on the reverse. Light travels directly. The coordinate interval between two successive visits of 8 to that point is therefore $H=\Delta x$ plus a correction of zero or $\pm1/2$. The replay checks $0<\Delta y/10000<H$ on every interval. Between visits go out and back at constant speed of magnitude $\sqrt{1-(\Delta y/(10000H))^2}$, reversing halfway. This realizes exactly $1/10000$ proper unit per signed entry at 8. Use finite kicks and place the intermediate marks by proper time.

Neither construction fits the untested links to other sites by this argument. The full [eight-book schedules](STAR.md) use a different timing convention. In particular coincident marks within a batch do not have a finite positive K. An independent upper bound on both duration spreads together with a quiet accelerometer would reject the stated calibration and plane assumptions jointly. It would not reject the signed payments.

Run the [replay](impulse.py) here with **python3 -IBS impulse.py**. The counts use the 704 original and 288 shifted settings, including both service orders. The acceleration and source tests are conditional predictions. No accelerometer or local stress record is in this archive.
