# Can a material ruler stretch the stationary dimer?

The two dimer owners can exchange their stocks by two enrolled routes. A separate material clock dates either booking. A neutral tracer restores every electric pointer and gives the same final source reading on both routes. A charged tracer leaves different, measurable pointer records. This distinguishes a change of route from a change in the separation of the source owners. The source’s response to independently measured proper strain remains open. [Mounted geometry, clock readings and exact controls](ruler.json) · [Replay](ruler.py)

## Exchange the same two endpoints by two routes

On the complete Level 2 sphere the direct dimer is 82–94. Its shortest alternative path after removing this link is 82–83–81–92–95–94. On both Level 202 cuts the endpoints are 1597173372 and 1597173375. The intermediate owners are 1597173361, 1597173363, 1597173362 and 1597173374 in that order. Reciprocal consent and each local turn verify that the detour traces the other five sides of a physical face. Its first and last links belong to the parked source’s holding list. They must be temporarily enabled for this intervention. [Stationary source specification](../PARK.md)

In the short book the two owners exchange once. In the long book exchange along all five links and then retrace the first four in reverse order. Both books implement the same transposition. Every intermediate stock is restored. Across a cut of the path the net charge transported depends only on the initial and final charges on one side. Each cut therefore sees zero final pointer change when the endpoint stocks have equal charge. The code checks all $7^4$ sharp assignments to the four intermediate owners, two orderings of the neutral source stocks, the equal-stock guard arm and a charged control. That control gives a signed change of −3 electric thirds on the direct link in one book and on each of the five other links in the other book.

For the stationary material source, a book acts by $+1$ on the even exchange eigenstate and by $-1$ on the odd one. Either sign preserves the corresponding measured parity and energy. This holds branchwise for the completed full-exchange books. During the detour, material can leave the parked subspace. The construction does not supply a slow equilibrium pressure stroke or a complete account of the mechanism performing that stroke.

## Read a clock made of matter

A separate pair, 315–312 on Level 2 or 1597173339–1597173337 on Level 202, is untouched by either book. The clock sites have equal enrolled degree. They and their immediate neighbours avoid the guide, the source roles and compensating charges. On matched copies install one neutral vacancy in this pair amid upper singles. Hold the pair’s exterior exchanges, retaining the load terms. Its two orders have equal diagonal energy, its exchange matrix element is $-1/2$, and no neutral swap changes the electric field. This clock preparation contributes the same material energy in either source arm. It uses the registered neutral generator and explicitly supplied clock exposures.

Start the vacancy at the first clock owner. After each commissioned stock exchange give the clock one fixed exposure with $\tan(\theta/2)=1/12$. After $k$ exposures the second owner reads the vacancy with probability $[\operatorname{Im}((12+i)^k)]^2/145^k$. All ten probabilities from zero through nine are distinct and increasing. The clock dates the operation through its own stock counts on matched copies.

| Booking | Probability at the far clock owner |
| --- | ---: |
| Direct exchange | $1/145$ |
| Direct exchange and one idle clock exposure | $576/21025$ |
| Five-link detour, nine exchanges | $13116132590561665921/28334269484119140625$ |
| Direct exchange and eight idle clock exposures | The same nine-exposure reading |

The source operations and clock pulses have a commissioned relative cadence. The idle control changes the elapsed hand reading while preserving the direct material booking. The clock measures that protocol duration. Its resolution of the alternatives supplies no proper displacement of the two dimer owners.

## A second material ruler reduces to the measured exchange gain

Consider timing transfer *on the dimer itself* on a fresh sharp-stock copy. At gain $J>0$ the hand gives $P_{v}(t)=\sin^2(Jt/2)$, and the first perfect transfer takes $\pi/J$ exposure units. An equivalent intrinsic length scale follows from the maximum difference of a diagonal label $f$ between the two endpoints, subject to $\lVert[H,f]\rVert\le1$. For the measured two-state generator its commutator has just two off-diagonal entries of magnitude $J|f(v)-f(u)|/2$. The maximum label difference is $2/J$. Both readings carry the same gain information. Neither provides an independently calibrated rod.

If independent observations establish that proper length is proportional to this transfer time across homogeneous strains, with the clock standard and proportionality held fixed, then $J(s)=e^{-s}$ for $s=\log(L/L_0)$ and $J(0)=1$. The material active-energy contrast on this model would be $(-1+J'(0))/2=-1$ in exchange units. That is a falsifiable additional constitutive relation. The enrolled face and neutral exchange alone do not supply the proportionality.

## What finite readings establish about pressure

Even granting independently calibrated log-length readings at $-h,0,h$ and exact measured gaps of 1 at all three, the midpoint derivative can have either sign. Let $f(s)=s[1-(s/h)^2]$. For any real $a$ the everywhere positive response
$$J_a(s)=[1+a f(s)/2]^2+f(s)^2$$
fits the three readings exactly and gives $J_a'(0)=a$. Taking $h=1/8$ and $a=0,1,2$ gives possible material active-energy contrasts of $-1/2,0,+1/2$. At the held strain $1/16$ the predicted gaps are respectively $4105/4096$, $17197/16384$ and $2249/2048$. These are distinguishing constitutive controls. For any finite set of nonzero measured strains $t_i$, replacing $f$ by $s\prod_i(1-s/t_i)$ gives the same ambiguity. Multiplying an existing positive fitted law by this positive factor preserves its sampled values and changes its baseline slope. [Checked positivity, derivative and uncertainty implications](StrainRuler.lean)

A qualified bound on the Taylor remainders can close a *bounded* derivative test. If the magnitude of the second derivative is at most $K$ over independently realized strains $[-h,h]$, and each measured gap $r_+,r_-$ has error at most $\epsilon$, then
$$\left|J'(0)-\frac{r_+-r_-}{2h}\right|\le Kh/2+\epsilon/h.$$
If each actual log-length differs from its nominal endpoint by at most $\delta$ and $|J'|\le B$ over the enlarged interval, use $\epsilon+B\delta$ for the gap error. Apply the resulting interval to $(-1+J'(0))/2$ and bound the supports’ stress independently. A fixed actuator gain change, a route count and an unqualified finite secant each leave that derivative unresolved.

From the RER checkout with the pinned release mounted:

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.mass_gravity.stress.strain.ruler
(cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam/openwave/row_26/mass_gravity/stress/strain/StrainRuler.lean)
~~~
