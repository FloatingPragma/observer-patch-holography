# Two orders test every plane direction

**2a and 2b · Level 202, seed 1486.** Use the [proposed unit laboratory][chart]. If **both** funded sponsors run on proper time, no direction of the positive plane pulse reproduces the two recorded priority orders at both 8 and 23. One of the sponsors would reach the comparison strictly late. A [single sponsor test](PLANE.md) already covers the proposed vertical direction. Here we allow any direction and keep the same direction across the two priorities.

## Which payments are compared?

Use [the same marked receipt K and triple index T](README.md#paid-comparisons). At 8 take the last row of the four returns. At 23 follow the first subsequent payments from K by occurrence along
$$
 19\longrightarrow8\longrightarrow3\longrightarrow10\longrightarrow23 .
$$

| Receiver | Worker paying | Sponsor paying | Triple at sponsor | Priority pairs |
|---|---:|---:|---:|---:|
| 8 | 21 | 19 | $T+2$ | 352 |
| 23 | 10 | 40 | $T+3$ | 96 |
| 23 | 10 | 40 | $T+4$ | 256 |

The [reader](read.py) checks that each pair reverses the order of the indicated payments. Both worker departures are downstream of K. In particular the final response at 21 follows an input from 8 enabled by triple $T+1$ at 19. Each reversal forces a tie when priority changes only the order of simultaneous arrivals. This is a comparison of signed orders. No worker has to report a coordinate time.

## The two differences have opposite signs

Keep the [nominal and alternative timing assumptions](PLANE.md#two-timing-accounts-of-the-same-books), with three specifications.

* In the nominal laboratory each flight and handling takes one, each recovery and funded period four. The regular hexagon and the two perpendicular sponsor links are supplied. Retain the directed flights and numerical timer settings. Workers may use either pilot or proper waits in the alternative.
* Both sponsors have proper waits in the alternative. Require the same intake, payment and grant history through the inputs of the comparisons. As in the [return test](README.md#what-the-dates-mean), priority leaves dates unchanged, so the two orders entail simultaneous intakes at 8 and 21.
* For a unit propagation direction n put $Z_i=n\cdot x_i$, $u=t-Z$, $\delta_{ij}=1+Z_i-Z_j$. The [positive profile][fit] extends over the apparatus. It starts after both initial grants and before actual receipt K. A tilted pulse may be centred at K. The incoming ray need not lie in one wavefront.

Write $e=x_{21}-x_8$, $v=x_{19}-x_8$, $x=n\cdot e$, $y=n\cdot v$. Since e and v are orthogonal unit vectors, $x^2+y^2\le1$. Central inversion exchanges 8 and 23, 21 and 10, 19 and 40. Thus the differences of worker and sponsor phase increments are
$$
 D_8=\delta_{21,8}-\delta_{19,8}=x-y=d,\qquad
 D_{23}=\delta_{10,23}-\delta_{40,23}=-d .
$$

For either comparison denote worker and sponsor departure phases by $u_a,u_b$, with hats in the alternative. A nominal tie gives $u_b-u_a=D$. By the [timing induction](PLANE.md#why-the-ordering-changes) with $S'=1/F$,
$$
 S(\hat u_b)=u_b,\qquad L=u_a-S(\hat u_a)\ge0,\qquad
 S(\hat u_b)-S(\hat u_a)=D+L.
$$
If $D>0$, both departures in the alternative are past onset and $S'<1$ between them. The sponsor therefore arrives strictly later. This covers every nonzero d.

## Even a direction with both differences zero fails

Choose $1/2\le\gamma<1$ with $S'\le\gamma$ from K onward. Such a bound exists since the profile increases after onset, including its linear tail. Write $r=1-\gamma$.

At 21 the [last return equation](README.md#what-the-dates-mean) has three terms. Relative to the nominal $T-2$ anchor in that equation, they are $12+4=16$, $4+4+4=12$ and $2\cdot4=8$. The input from 8 at $T+1$ therefore sets the response. In the alternative, the other two terms in S units remain at least four below the nominal response by the timing induction. The flight from 8 to 21 in the first term begins after K and advances S by at most $\gamma\delta_{8,21}$. Handling can recover none of the deficit. Since $\delta_{8,21}=1-x\le2$, taking the later response still leaves
$$
 L_8\ge r(1-x).
$$
Here $L_8$ denotes the loss at the worker sending **to** 8. If $d=0$, then $x=y\le1/\sqrt2$. Hence $L_8>0$, which again makes the sponsor strictly late.

## Size of the missed coincidence

The proof gives a uniform lower bound in nominal flight units. It applies if the timings up to the compared departures preserve the required inputs. If an earlier order already fails, the alternative has already lost that comparison. Define $g$ as the arrival date of the sponsor minus that of the worker. Whenever $D+L\ge0$, the departure from the worker is after K, so
$$
 g=\hat u_b-\hat u_a-D\ \ge\ (L+rD)/\gamma .
$$
With $c=1-1/\sqrt2$,
$$
 \boxed{\max(g_8,g_{23})\ge r^2c/\gamma .}
$$

* If $d\ge0$, then $y\le1/\sqrt2$. At 8 the numerator is at least $r(1-x+d)=r(1-y)\ge rc$.
* If $d<0$, then $x\le1/\sqrt2$. For $-d\ge rc$ the comparison at 23 suffices. Otherwise $L_8+d\ge rc+d>0$ and both bounds apply. Their sum is at least $rc/\gamma$. Half of this suffices since $r\le1/2$.

This is a conditional size, with no independently measured value of $\gamma$. Coarse coincidence bins would also require a bound on the error of the earlier timing inferences. Pilot control, changed flights and a flat traffic account remain possible. The calculation compares a proposed gravitational clock reading with the records. It does not identify the tag as a source of stress or establish that either sponsor measures proper time.

[chart]: ../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/PREDICTION.md
[fit]: ../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/FIT.md
