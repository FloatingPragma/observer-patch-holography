# How much room is there for flight?

**2a · 2b.** Start with a chain from a local contact at A through B and back, in at most $m$ active intervals on A's clock. Grant a causal path through the indicated patches. Use one A period for time and the distance covered in that time by the proposed limiting signal for length. Finite speed alone then limits the optical separation of two stationary patches to $m/2$. No subtraction for queueing, relay or processing time enters this bound. A protocol that orders comparisons without sending a physical signal through each patch need not obey this interpretation.

## What supplies the second estimate of separation?

1. In the [first two writes](scale.py), let the recorded lower home gain be $J$. The first pulse $U$ follows from the two offers, their port and the prescribed preparation. Compute the normalized loop gradient $G$ from the pulses. Use the family
   $U'=U\exp(-pG)\exp(dJY)$, where $Y=i\,\mathrm{diag}(1/3,1/3,1/3,-1/2,-1/2)$ and $p=bd$ is kick times drift. This is a proposed measurement model of the next trace. We also calculate the reference using opposite contact words and a separate implementation. No latent link array enters the reader.
2. For a ring whose signed sum of gains vanishes the last factor cancels. Compare both complex traces to the **second** loop records with supplied independent Gaussian variance three per quadrature. This uses only the measured first contacts, the supplied apparatus and the later readings. They are available at seal. The selection uses no measured loop amplitudes. The [law](../../unison_shuttle/law.py) uses noisy electrical closes in the next ballot. Its separate loop noise never feeds back. Conditioning on the realized paths therefore leaves this loop detector law unchanged.
3. Use the [Spindle spacing argument](../../unison_spindle/SPACING.md) only if a single isotropic action supplies both the integrated kinetic coefficient on links and the magnetic coefficient per dual area. With $P$ the time of one gauge step in A periods, its equilateral dual length obeys $(L/P)^2=2/(9p)$. With $F$ triangles the nominal total area is $3\sqrt3 F L^2/4$. Assign that total to a round shell. Taking $P=1$ gives the area radius
   $W=\sqrt{(3\sqrt3 F/(16\pi))\,2/(9p)}$.
4. Independently put the contacts anywhere in their closed spherical triangles under the [radial chart](../../unison/round_screen/geometry.py). This preserves the assigned total area. The projected cells have unequal areas. The angular assignment, identification of the speed and transfer of the initial calibration to the later trip are all assumptions. In particular area alone does not locate a contact in a holographic reconstruction.

### How uncertain is the ruler?

Compare each proposed product in $[0,2/3]$ to the fixed reference $1/9$ using a likelihood ratio. A proposed true value has expected reference-to-true density ratio one conditional on the preparation, so its probability of exclusion by a threshold $K$ is at most $1/K$ under this model. Take the union bound over the stated runs. This is a model-conditional calculation. It does not include systematic errors in the chart, the action, the noise law or clock transfer.

The code bounds the score between nodes on 864 intervals. For block size $B$, let $H$ sum the operator norms of the generators around the ring. Unitarity bounds the first two trace derivatives by $BH$ and $BH^2$. For reading $y$ the absolute second derivative of the log likelihood is bounded by $(B|y|+2B^2)H^2/3$. Sum, multiply by the squared mesh width divided by eight and add $10^{-5}$ for numerical margin. Retain a cell whenever either endpoint with that allowance could meet the threshold. In the [full follow-up](full.py) also allow the entire central angle $d/6$ with harmonics $h=2w,-3w$ for signed circulation $w$. Bound the angular interpolation error similarly with $B|y|h^2/3$ on 1,536 intervals. See [the original derivation](../../unison_spindle/SPACING.md). The calculations are numerical, without a formal floating-point enclosure.

The [controlled calibration](scale.json) uses $K=300$ on the three successful circuits, giving nominal simultaneous coverage at least 99% under the model. A [separate matrix exponential calculation](audit.py) recovers the same retained cells. The reference upper-tail probabilities are diagnostics.

| Level | Rings | Retained p, rounded out | Reference tail | Lower W | Minimum trip through B | Minimum via ordered stops |
|---|---:|---|---:|---:|---:|---:|
| 1 | 27 | 0–0.25849 | 0.174 | 2.666 | 4.786 | 6.980 |
| 2 | 127 | 0.05092–0.18210 | 0.549 | 6.353 | 17.979 | 24.473 |
| 3 | 567 | 0.07407–0.13195 | 0.882 | 14.928 | 47.973 | 68.260 |

Both trip columns are lower bounds in a Euclidean ball with arbitrary interior shortcuts. Only **one** write is available. Even at the prior upper limit $p=2/3$ all three controlled two-leg bounds exceed one. A retained endpoint at zero permits arbitrarily large radius in this reading.

## Travel in a ball

Let $v$ be a unit axis. If its projection on every vertex of A is at least $a>0$, and on every vertex of B at most $-b<0$, the unit chord between arbitrary points of the patches is at least $c=a+b$. A convex combination has norm at most one, so radial normalization only strengthens each signed inequality. The primary axis is the normalized difference of the two unit centre directions. Subtract $10^{-9}$ from the gap and $10^{-8}$ from the radius. [Lean](Bound.lean) checks the finite projection and budget implication once supplied with the contact placement and speed bounds.

In a static optical ball $d\rho^2+w(\rho)^2 d\Omega^2$, take a regular centre and $w=W$ at both patches. Suppose $|w'|\le\sqrt{1+\kappa^2w^2}$. Map each point radially to radius $\operatorname{asinh}(\kappa w)/\kappa$ in hyperbolic space of curvature $-\kappa^2$. The radial derivative has absolute value at most one. Angular lengths are preserved. Thus the length of every path dominates the model geodesic distance. The hyperboloid inner product at equal radius gives $\cosh(\kappa D)=1+(\kappa W c)^2/2$ for chord $c$. The lower bound on each leg is

$$
D_\kappa(c)=2\operatorname{asinh}(\kappa W c/2)/\kappa,\qquad D_0(c)=Wc.
$$

In particular $2D_\kappa(c)\le m$ is necessary even if all intermediate locations are unknown. If the carrier must also visit the recorded intermediate patches in order, the sum along **any** ordered subsequence is a lower bound. [The calculation](travel.py) takes the largest such sum by accumulating the best sum ending at each visit. It allows the two contacts at A to be at different points. The known signs do not establish a material trajectory through every location.

## Which gravity measurements would it take?

* For a static physical metric $-N^2dt^2+g$ with $N(A)=1$, take the optical metric $g/N^2$. Alternatively impose the radial derivative bound on the **spatial** metric $g$. Then the sum of spatial bounds must be at most $N_{\max}m$. With $\kappa=0$ on space, the controlled L3 path requires a maximum clock rate at least 47.97 times A's rate, or 68.26 if all stops are physical. There is no measurement of a clock with that rate here.
* With the optical metric itself constrained, the three [numerical lower bounds](travel.json) on $\kappa$ from B alone are 14.07, 20.95 and 25.69 per A unit. Using the full ordered paths gives 36.63, 100.68 and 301.02. These are restrictions on a model class. They do not measure a curvature scalar.
* For an evolving optical metric $g_t\ge b(t)^2 g_0$ in a common chart with zero shift, a causal curve has initial-metric length at most $\int_0^m dt/b(t)$. Use fixed coordinate patches on the initial sphere. Noncontraction during that interval cannot help. For $m=1$, $b(t)=e^{-Ht}$ and a flat initial ball the two-leg test alone requires $H$ at least 2.59, 4.37 and 5.59 respectively. This comparison says nothing about growth in the number of places an observer has surveyed.
* Dropping the shell placement also changes the result. In Euclidean space, points at radii $r,s$ have squared separation $(r-s)^2+rs\,c^2$. If all three events have radii at least $r_0$, then $2r_0c\le m$. On the L3 control, at least one of the three would need to be within 0.312 of the centre if its angular support is retained.

### A timing control that fits

One can supply a very different static clock profile. Take $N_c=\sqrt{1+(\kappa W)^2}$, $R=N_c/\kappa$, spatial radius function $R\sin(\ell/R)$, lapse $N_c\cos(\ell/R)$ and a shell of radius $W$ before the equator. The shell lapse is one. The optical radial distance to the shell is $\operatorname{asinh}(\kappa W)/\kappa$. A route through the centre costs at most twice this per leg. Even charging every L3 leg that amount, at nominal $W$ and $\kappa=2048$ the 75 legs fit within 0.814 periods. The required central rate exceeds 33,000. This supplied static patch only fits a **timing inequality**. It predicts no measured clock or source response. Many other assignments, including purely operational contacts on the screen, remain viable.

For comparison [Gao and Wald](https://arxiv.org/abs/gr-qc/0007021) establish delay results with specific causal and geometric hypotheses. No such result about a conformal boundary is being applied to a finite set of homes. The [OPH clocks and echoes proposition](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex) (`prop:cap-echo`) needs separate stationary clock and light-return functions. Neither is supplied by these interventions. The fixed-volume step in [Jacobson's argument](https://arxiv.org/abs/1505.04753) and OPH's `thm:record-stationarity` and `thm:record-area-response` still needs the entropy and area comparison for the same measured source and physical volume. A fast response to an offer does not close that premise.
