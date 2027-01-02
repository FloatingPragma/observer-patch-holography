# Can the signal select the geometry?

**Level-indexed repair v0.1 · 2b.** The [six reports](README.md) test one signal. The following inverse test concerns a class of effective signals one might extract from records. Its hypotheses include continuous travel thresholds, spatial homogeneity and reversibility in a stationary chart. We do not assume angles, boosts, a quadratic metric or a moving clock. The final law remains open.

## A planar test with two speeds

Let F be any norm on a real spatial plane. Use a single additive time coordinate for the stationary description. The earliest signal from zero can reach z at time t exactly when F(z) ≤ t. Here t is a variable in the proposed description. No scheduler date is used. Assume that the arms are translated in this chart, and that endpoint costs have been removed or cancel in a loop. The comparison uses the continuous thresholds, before rounding to appointments.

Pick any e with F(e)=1. Give all roles the same velocity se, with 0<s<1. The minimum delay to a role initially displaced by p solves

    T_s(p) = F(p + s T_s(p) e).

That equation has a unique nonnegative solution. Increasing t by h increases F(p+st e) by at most sh, so the gap t−F(p+st e) grows strictly and without bound.

**Claim.** Suppose every triangle has the same total minimum delay in both directions at speed 1/2 and again at speed 1/3 along e. Then F² is a positive quadratic form. Conversely a quadratic F² gives equal totals at every subluminal velocity. The two speeds use the stationary signal speed along e as one. Testing one triangle can refute the premise. Passing a finite list alone cannot certify it on a continuum.

### From the two loops to a continuous family

1. Set f_s(p) = (T_s(p)−T_s(−p))/2. Apply the equality to sides p, q and −p−q. It gives additivity, hence linearity by continuity. Along e the two waits are 1/(1−s) and 1/(1+s), so f_s(e)=s/(1−s²).

2. Write C for the cone t ≥ F(z). Change variables to p=z−st e and u=t−f_s(p). The cone becomes u ≥ (T_s(p)+T_s(−p))/2. The reflection (u,p) to (u,−p) therefore preserves C in the original coordinates. Call its pullback R_s. At rest R_0 just negates z.

3. Write z=xe+y with y in the kernel of f_s. The composition B_s=R_s R_0 fixes the transverse vector (0,y). Direct substitution gives

       t_new = ((1+s²)t + 2s x)/(1−s²)
       x_new = (2s t + (1+s²)x)/(1−s²).

   Thus t+x is multiplied by (1+s)/(1−s) and t−x by its reciprocal. The t,x plane is common to both maps. The transverse line might at first depend on s.

4. Both maps act as the identity modulo that common plane. Their restrictions to the plane commute. Their commutator is consequently I+N where N has image in the plane and vanishes on it. If N were nonzero, some interior point w of C would have Nw nonzero. All w+nNw for integer n of either sign lie in C since N²=0. Scaling and taking limits puts both Nw and −Nw in the closed cone, impossible for a norm. So the maps commute. Each must preserve the other's fixed line and act there as the identity since it fixes the quotient. Their transverse lines coincide.

5. The two multipliers are 3 and 2. Integer powers and products are dense in the positive reals. Indeed the logarithms have irrational ratio by unique factorization. The pigeonhole principle gives arbitrarily small positive differences of integer multiples, whose integer multiples approximate any real number. Closedness gives cone invariance under all positive multipliers and their inverses.

6. On the boundary t=F(xe+y) we have t≥|x| since every multiplier gives a nonnegative time. For y nonzero equality would take the boundary to (0,y) in the limit as one multiplier tends to zero or infinity. Thus we can equalize t+x and t−x. The boundary then reads √(t²−x²)=F(y). This proves

       F(xe+y)² = x² + F(y)².

   The transverse space in the plane is a line. Its squared norm is quadratic by homogeneity. In higher dimension the calculation only splits off e. One could still have x² plus the square of a hexagonal norm on two remaining coordinates.

Conversely, write Q=F² and g for its associated inner product. At any velocity v of squared norm below one the positive solution is

    T_v(p) = [g(p,v) + √(g(p,v)² + (1−Q(v)) Q(p))] / (1−Q(v)).

The difference on reversing p is linear in p and sums to zero on every closed polygon. This proves the converse.

### Why use two speeds?

Here is an explicit reversible counterexample for one speed. Put h=log 3, k=2π/h and choose 0<c<1/(1+k²). On |x|<1 let the stationary unit ball have vertical half-width

    w(x) = √(1−x²) [1 + c cos(k atanh x)].

Close it with points (±1,0). With b(r)=1+c cos(kr), differentiation gives w''(x)=(b''−b)/(1−x²)^(3/2)<0. The body is convex, centrally symmetric and has interior. Its norm has a nonquadratic square because the ratio w(x)/√(1−x²) varies despite reflection symmetry in both axes.

In the cone the width is √(t²−x²) b(atanh(x/t)). Multiplying t+x by 3 and t−x by 1/3 adds h to the argument of b, preserving the width. Composing with rest reflection gives exactly the reflection in step 2 for s=1/2 and f_s(x,y)=sx/(1−s²). Its invariance makes the delay after this linear adjustment even, so every triangle passes at that speed. This example also explains the need for the two multipliers to have incommensurate logarithms.

## A second route using slow motion

For a velocity εv let A_v(x) be the right derivative at zero of the difference of the two opposite waits. Write G=F². The fixed point equation gives

    A_v(x) = (G'_+(x;v) + G'_−(x;v))/2,

where the derivatives are along the line x+rv. Indeed the wait tends to F(x), so the first forward change is F(x) times the right derivative of F. Reversibility gives the negative left derivative for the opposite wait. At zero both sides vanish. This proof includes polygonal norms.

Define the signed first variation of a loop by D_v(x,y)=A_v(x+y)−A_v(x)−A_v(y). With that orientation one has exactly

    G(x+y)+G(x−y)−2G(x)−2G(y) = ∫₀¹ D_y(x−uy,y) du.

On this line G is convex. Its two derivatives agree almost everywhere and integrate to the endpoint differences. Use A_y(y)=2G(y) in the integral. The magnitude of a parallelogram defect is therefore a lower bound on the supremum of the loop differences per unit drift on this family. For the chart H and the two basis vectors the defect is 4+1−2−2=1.

Even one direction v spanning a line in a plane suffices if the first variation vanishes on every triangle. Then A_v is additive and homogeneous, hence linear. Integrating along that line gives G(x+rv)=G(x)+r A_v(x)+r²G(v). Take x on a complementary line. Every term is quadratic in the two coordinates. This is a limit statement. One finite speed cannot replace the derivative.

## Applying the test to first reports

The [measured chart](README.md) gives H=max(|x|, |y|, |x+y|) on the selected displacements. In its homogeneous extension let l run over ±x, ±y and ±(x+y). Solving the six inequalities gives

    T_v(p) = max_l l(p)/(1−l(v)).

At v=(1/2,0) the three forward waits are 4,4,14 closes and the reverse waits are 14/3,10,12. Rounding each up to a multiple of two gives the first appointment gaps. At rest H is reversible. At any nonzero subluminal drift the homogeneous extension has a triangle with unequal totals. To see this, the six linear forms above are the vertices of a convex hexagon in the dual plane. Each is exposed because translating the unit ball preserves all six facets. A linear odd part of the maximum would make the hexagon centrally symmetric after subtracting that linear part. Indeed the maximum after subtraction would be even, and its values determine the convex polygon by supporting half-planes. Inversion must pair cyclically opposite vertices, which lie on three distinct lines through zero. Their common midpoint could only be zero, forcing l(v)=0 for all six directions. This contradicts nonzero drift.

This last argument concerns continuous thresholds. For rational drift choose an integer sampling period q with qv integral. By continuity choose a rational triangle with strict loop difference. Scale to integral sides and then large enough that the longer sum exceeds the shorter by more than 6q and every wait exceeds 2q. Round the short loop up to multiples of q and the longer one strictly down. The latter still has the larger total, so reduce its gaps by whole periods to equalize the totals while keeping them positive. The resulting three hits and three misses need a chart large enough to hold them. Only the [registered lists](PLAN.md) were measured here.

### Which comparisons would suffice in three spatial dimensions?

The proof works for any two positive subluminal speeds whose factors (1+s)/(1−s) share no positive integer power. For instance 1/2 and 4/5 give factors 3 and 9. The example just given passes both because the second shift is twice the first. More generally if two logarithms are integer multiples of one period, use that period in the width formula. This is an exact criterion for the two speeds to force a quadratic square in the plane. The density argument supplies no error estimate for approximate agreement.

In three spatial dimensions require two independent unit directions e and d, each with a sufficient pair of speeds. Require triangle equality on **all spatial displacements** at each velocity. The proof through step 6 still applies for each direction. The common fixed space for a given pair now projects bijectively to the transverse quotient, so commuting again makes it pointwise fixed by both maps. With G=F² and the linear longitudinal coordinate l_e from that splitting,

    G(z+xe) = G(z) + 2x l_e(z) + x².

Choose a third vector u completing the basis. Apply the formula first along d from zu and then along e. The result is

    G(zu+yd+xe) = z² G(u) + 2yz l_d(u) + y²
                   + 2xz l_e(u) + 2xy l_e(d) + x².

This is positive quadratic. One direction would leave an arbitrary norm in the transverse plane. A planar roster supplies no evidence of an independent third coordinate. The extra direction and the extent of the displacement survey are hypotheses for a reconstructed volume.

### Which periodic signals can we rule out in advance?

Consider a stationary chart with a finite list of internal states and transitions, repeated by translation. Each transition has a fixed displacement and positive duration. Allow all walks on the resulting finite, strongly connected directed graph, starting at one internal state. Ask for the limiting velocities of individual paths of unbounded duration. This model applies to a first report only if its reach comes from the union of such paths. It does not describe general collective responses.

The limiting set is the convex hull of the mean velocities of the simple directed cycles. Removing cycles leaves a path of bounded length. Displacement and duration add, so in the limit only the cycle velocities, weighted by duration, remain. Conversely repeat each required cycle in proportion to its desired time share divided by its duration. Connect successive blocks by fixed paths and let the number of repetitions grow. The connectors have vanishing weight. There are finitely many simple cycles.

If this hull is a full-dimensional reversible unit ball in the plane, it is polygonal. It cannot satisfy the two-speed conclusion exactly. More quantitatively, suppose the ball has m vertices and its squared norm differs from a positive quadratic form by at most relative error e<1 in every direction. Make the quadratic form Euclidean by a linear change. Then every radius lies between 1/√(1+e) and 1/√(1−e). Two consecutive vertices span an angle at least 2π/m. At the bisector the chord radius is the harmonic mean of their radii times the cosine of half the angle. Hence

    e ≥ (1−cos²(π/m))/(1+cos²(π/m)).

A regular polygon with the scale chosen to balance the two errors attains the bound. Six vertices give 1/7, in agreement with the [continuous calculation](ERROR.md). This limits a proposed explanation by finitely many repeating routes. It places no such limit on the full repair law with changing traffic, on a signed sum with cancellations, or on an independently measured field mode.

## Which additional reading would set a clock rate?

For a quadratic signal choose a transverse separation p with g(p,v)=0. The stationary round trip takes 2F(p). Along the parallel routes it takes 2F(p)/√(1−Q(v)) in the stationary description. **If** a transported instrument keeps this separation and records the same ticks per such return as at rest, its mean rate relative to the stationary clock must be √(1−Q(v)). Either a changing arm or a changing oscillator can defeat this inference. Loop agreement alone leaves the tick rate free.

There is an independent count to compare under one more hypothesis. Assume a constant density of counted events per chart volume. After choosing the longitudinal axis along the displacement, the resulting continuous family preserves volume and takes a timelike interval to a resting one of duration √(t²−Q(z)). The region between its two signal cones therefore has volume proportional to (t²−Q(z))^(3/2) in the plane, by scaling. The [actual contact count](../VOLUME.md) has a different dependence. Neither the density assumption nor a transverse material standard has been established by the first reports. Finding a third spatial coordinate, a quantum field or a source-dependent metric requires separate evidence.
