# Which spacetimes fit the 120 Rays records?

[Offline explorer](explorer.html) · [Verifier](causet.py) · [Results for both releases](causet.json) · [Rays](../README.md)

**The 20 observers’ records admit an exact causal embedding in a curved 3+1D spacetime. The same comparisons also fit 2+1D.** Which transfers count matters even for flat space. If every eligible sender counts, flat 3+1D spacetime fails with the observers on their fixed bearings, however their ranges and times vary. If the records must identify the sender, those same bearings admit a flat embedding.

Open the explorer locally. Compare home 1 on write two with home 0 on write three. On release 23122631, home 1 can supply both (0,4) and (2,2) to home 0. Home 4 can also supply the first, and home 6 the second. The first order places 1’s write in the past of 0’s. The second leaves them incomparable.

## Two orders from the same records

Each home has six nonempty additions, containing 6, 6, 3, 15, 15 and 15 new addresses. Event $(k,i)$ means home $i$ making its $k$th addition. The first addition records the paired readings already obtained by the authors. The test omits the earlier operations within each lap. It uses neither scheduling timestamps nor a universal clock.

The [reader](records.py) checks the two 20-home [archives](../records/) for seeds 23122631 and 23122632. Homes compare full paired words at shared addresses. Their openings identify three neighbors each and recover the dodecahedral contact graph. Join successive additions at each home. For a neighbor transfer, intersect what the sender offers with the receiver’s next new addresses. The [publication rule](../law.py#L196-L241) offers the whole accumulated book after write three and the fresh batch on other steps. The first two steps stay within the corners shared with the receiver.

| Transition | 1→2 | 2→3 | 3→4 | 4→5 | 5→6 |
| --- | ---: | ---: | ---: | ---: | ---: |
| New addresses offered per directed contact | 2 | 2 | 5 | 10 | 5 |
| Of these, available only from this neighbor | 2 | 0 | 5 | 0 | 5 |

**Eligible** retains every nonempty intersection. **Unique last hop** requires at least one key absent from the other neighbors’ offers. Both take transitive closure with the 100 local links. Neither identifies a first copy among duplicates or implies that a later word depended on every earlier entry.

| Order | Neighbor links | Strictly ordered pairs | Incomparable pairs |
| --- | ---: | ---: | ---: |
| Eligible | 300 | 3,320 | 3,820 |
| Unique last hop | 180 | 1,800 | 5,340 |

The 7,140 pairs of distinct events are counted once each. Both releases give identical relations. For $k<l$, event $(k,i)$ precedes $(l,j)$ exactly when the graph distance $D(i,j)$ is at most the number of permitted neighbor steps between writes $k$ and $l$. Each step allows staying home. Each permitted step allows moving to any neighbor, so a shortest path suffices. The eligible order thus realizes [the paper’s contact order](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L294-L305), $k+D(i,j)\le l$. Unique last hop omits the two transitions with no identifiable sender from the hop budget.

## Curved embeddings

Use a round spatial sphere $S^d$ with conformal time $\eta$ and metric

$$
ds^2=a(\eta)^2(-d\eta^2+d\Omega_d^2),\qquad a(\eta)>0.
$$

A causal signal can traverse at most the forward conformal interval in angular distance. A shortest great-circle arc realizes any allowed separation. This gives an if-and-only-if test of the order. The static product cylinder takes $a=1$. Any positive smooth scale factor gives the same test. The following spacings are chosen for the embedding, expressed in degrees.

| Order | Consecutive conformal intervals |
| --- | --- |
| Eligible | 43°, 43°, 43°, 43°, 43° |
| Unique last hop | 43°, 1°, 43°, 1°, 43° |

For **2+1D**, keep home $i$ at the [calibrated unit direction](README.md#what-the-observers-compare) $u_i$ of its icosahedral face center on $S^2$. For **3+1D**, place it on $S^3$ at

$$
q_i=(\cos\alpha_i\,u_i,\sin\alpha_i),\qquad \alpha_i=\pm0.25^\circ.
$$

The sign comes from the final count of the least address in the first addition. The latitude rule is an **artificial control**. On each release five of the $q_i$ are affinely independent in $\mathbb R^4$, so the points do extend beyond a round two-sphere. Their displacements from the equator change any pair separation by at most 0.5°. The verifier checks both placements in both orders on all 14,280 directed comparisons per release using 192-bit interval arithmetic, including the incomparable pairs. This is a fit of event order. Requiring each accumulated book to be a cap with specified membership on the sky is a [separate test](README.md).

## A flat-space test with fixed bearings

Keep the eligible order and try to put each event in Minkowski space at $(t_{ki},r_{ki}u_i)$ with arbitrary times and arbitrary $r_{ki}\ge0$. Set light speed to one. Let $T_k,R_k$ be the means over homes at write $k$. Averaging is a proof device and assumes no synchronization.

Adjacent bearings have $c=\cos\theta=\sqrt5/3$. Each directed neighbor link requires a time difference at least

$$
f(r,s)=\sqrt{r^2+s^2-2crs}=\|(r-cs,s\sin\theta)\|.
$$

This norm of a linear map is convex. Every home occurs equally often at either end of the 60 directed contacts per step. Jensen’s inequality therefore gives $T_{k+1}-T_k\ge f(R_k,R_{k+1})$.

Antipodes are five contacts apart. Across four steps each antipodal pair must be spacelike. Averaging the strict distance bounds for writes 1 to 5 and 2 to 6 gives

$$
T_5-T_1<R_1+R_5,\qquad T_6-T_2<R_2+R_6.
$$

Write $M=\sum_{k=2}^4 f(R_k,R_{k+1})$. Add these inequalities and use the lower bounds for the five steps. The middle three steps occur twice. Since $f(R_1,R_2)\ge R_1-cR_2$ and $f(R_5,R_6)\ge R_6-cR_5$,

$$
2M<(1+c)(R_2+R_5).
$$

Now draw four planar points with radii $R_2,\ldots,R_5$ at angles $0,\theta,2\theta,3\theta$. Their path has length $M$. The endpoint chord gives

$$
M^2\ge (R_2-R_5)^2\cos^2(3\theta/2)+(R_2+R_5)^2\sin^2(3\theta/2).
$$

But $2\sin(3\theta/2)>1+c$ (approximately 1.77748 versus 1.74536). This contradicts the strict upper bound, including when $R_2+R_5=0$. The exclusion requires the fixed bearings around one spatial origin in one inertial frame. Unrestricted Minkowski embeddings remain a separate question.

**Unique last hop admits a flat fit on those bearings.** Center its conformal times at zero, giving $(-65.5,-22.5,-21.5,21.5,22.5,65.5)$ degrees. Use $(t,\mathbf x)=(\tan\eta,\sec\eta\,u_i)$. Time increases and both cosines below are positive. For any two events,

$$
\|\Delta\mathbf x\|^2-(\Delta t)^2
=\frac{2\{\cos(\eta'-\eta)-u_i\cdot u_j\}}{\cos\eta\cos\eta'}.
$$

All gaps are below 180°, so the sign reproduces exactly the checked $S^2$ causal comparison. This control shows why a claim about curvature must specify which order the observers can establish.

## What observers still need to measure

The placements provide no conversion from writes to proper time. Along a comoving history the duration is $\int a(\eta)\,d\eta$, which varies freely across these fits. The [inherited-word clock control](README.md#clock-control) also shows why identifying receptions by address needs independent calibration.

The [normal-translation theorem](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1239-L1260) starts from two filtered readings $\alpha,\beta$ in the stated limit. It preserves their two-point functions and requires the derivative of the translated first reading at zero to equal the second. Those hypotheses fix the translation $\Phi_z=\cos(qz)\alpha+\sin(qz)\beta/q$. A latitude assigned to each home supplies none of those comparisons. Recovering a physical third direction, a clock scale and a gravitational response from the same records remains open.

## Replay

From the repository root with the [geometry dependencies](README.md#replay), run the command below and compare the output with [causet.json](causet.json). The optional flag `--export events.json` writes events, transfers with witness addresses, ordered pairs and positions to a new file. The [standalone explorer](explorer.html) embeds the first release’s coordinates and checks the two relations locally.

~~~sh
python -m model.candidate_laws.rays.geometry.causet
~~~
