# Positive route tags give equal first-return clocks at every age

**OW-27 · 2a.** Use the [same monitored fork](bearing_candidates.md)
in v5 Level 202 job `20261216-v5-r13952-02`, shot zero. Add 1600534000
to the names. Keep the isolated seven homes, blank links, exterior,
$(2,i)/\sqrt5$ launch on 729–731, all position records and registered
order. On fresh copies extend the deadline from two to 32 **source**
appointments. Keep refusals and late returns. The archive locates the
apparatus. The [simulated counts](occupied_mirrors.json) come from the
[follow-up](occupied_mirrors.py).

After departure at 731 with probability $\alpha=9/10$, stop on first
presence just before the source acts again. Count empty appointments too.
Now require a **positive occupancy** at H = 728 or A = 730, optionally
also J = 776 or B = 777 respectively. Read all layers, including
intermediate visits within one source period. A tag is an entry in the
matched reports, with no extra turn. The earlier common near return stays
at 731 throughout. It carries **neither** tag.

| First possible record | Source visits | Per launch, per listed route | Counts in 262144 trials |
|---|---:|---:|---:|
| Neither | 1 | 9/40 | 59067 |
| H alone or A alone | 2 | 9/160 | 14717, 14883 |
| HJ alone or AB alone | 3 | 9/320 | 7454, 7347 |
| H then A, neither deep | 3 | 9/640 | 3736 |

## Why the equality holds for all stops

Between source checks the active turns at 731 are first toward H, then
toward A. Each contact hitting the single chooses fairly. On leaving H
back to 731 the signal can therefore enter A immediately. Leaving A
ends the excursion at the next check. Visiting A then H before that
check is impossible. Conditional on departure, the four route classes
(neither, H side only, A side only, both in that order) have weight
$1/4$ each. The two choices are whether to enter H and, at 731 after
skipping or exiting H, whether to enter A.

For an entered arm let $K$ count source periods from entry until it
transfers back to 731. The deep contact randomizes the two seats
before every next exit opportunity. Thus exit has probability $1/4$
(near, then transfer) and occurs almost surely. Avoiding the deep seat
through exit requires staying near at each deep contact and the prescribed
stay or exit at each next inner contact. Hence, for either arm and $k\ge1$,

$$
g_k=\Pr(K=k)=\tfrac14(3/4)^{k-1},\qquad
h_k=\Pr(K=k,\ \text{no deep tag})=4^{-k}.
$$

Use $g-h$ for a positive deep tag. A single arm returns at $1+K$.
Both return at $1+K_H+K_A$ with independent factors by the sharp
transfer at 731. Multiply the appropriate kernel or convolution by
$\alpha/4$. Convolution commutes, so even with both arms counted, swapping
the names of the two occupancy reports leaves every first-return
frequency unchanged. **The detailed order remains distinguishable.**
For instance before the very first source check H was reached with
probability $9/20$ and A with $9/40$. Equal first-return laws do not
entail equal arrival rates at the two arms.
For $n\ge1$ the unconditioned mass still away after $n$ checks is

$$
\alpha\,\frac{n+8}{12}(3/4)^{n-1},
$$

by summing the two geometric tails and one two-arm tail. The replay
records 26076 refusals and 110 still away. [Checks](test_occupied_mirrors.py)
verify native gates, exact stopped laws through 32 and 19 sample bins
within .007 absolute error (joint Hoeffding bound below $10^{-9}$).

## A source-only control at two appointments

Keep the sharp departure and ask for first return before each source
turn on fresh copies. Leave the interior coherent. A first miss projects
out both source seats together, preserving the alternatives at H and A.
With stay $r=(1-i)/2$ and transfer $t=(1+i)/2$, only H and A can then
return by appointment two. Their amplitudes at 731 are $trtr$ and
$rtrt$, both $1/4$ relative to departure. Per attempted launch the
first return at appointment one still has probability $\alpha/4$.
At appointment two the [native gate check](test_occupied_mirrors.py)
predicts $\alpha|1/4+1/4|^2=9/40$ versus $9/80$ with the two
contributions recorded separately. A single sharp question “occupied
at H?” on the first miss removes this interference, even if discarded.
These are exact predictions on different copies. The coherent reader
cannot also claim the route tags.

## Why a longer coherent record cannot assign an arm

For the same source-only questions, let $z$ count complete source
periods, starting with the period of departure. At an arm's inner turn
let $u,v$ be the incident amplitudes at 731 and at its near seat.
The outgoing amplitudes are $ru+tv$ and $tu+rv$. The outer contact
acts exactly once before the next inner turn, and both arms start
empty. Summing the repeated stays at the far seat gives the arm's
formal series

$$
 R=r+\frac{t^2z}{1-rz},\qquad
 v=zR(tu+rv),\qquad S=\frac{ru+tv}{u}
 =r+\frac{t^2zR}{1-rzR}.
$$

The unnormalized miss clears 731 at each source appointment. The
outgoing amplitude from the H side enters the A side immediately.
Thus the first-return amplitude at appointment $n$ conditional on
departure is the coefficient of $z^{n-1}$ in $S_H S_A$. This also
holds with different fixed scalar responses in the two arms, provided
they start empty, are independent and keep this order. Their series
commute. The source cannot label an arm from a first-return probability
at any appointment. This ambiguity concerns the source alone.
[Direct propagation](test_occupied_mirrors.py) checks all 32 complex
coefficients against the native layers.

**2b · Directions.** The two contact midpoints align in all 28 views.
The **occupied seats** H and J do not. Their doubled displacements from
the source midpoint are $(-2,a,1)$ and $(-6,-a,-1)$ for $a=1,2$.
The first has dot product $3-a^2$ with the radial step $(-2,-a,-1)$,
pointing backward in 14 views. Timing alone cannot identify these as
mirrors at a common physical launch angle. The [oblique delay
comparison](../row_26/alternative.md) remains open.

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_27
.venv/bin/python -B -m "$p.occupied_mirrors"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_occupied_mirrors"
~~~
