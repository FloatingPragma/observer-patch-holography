# Can C reconstruct D’s source entropy?

**2a · Yes with one local release reading.** Use the [five matched homes](fork.py)
at roster 204 under the [entry conditions](fork_audit.md). C is
1600534731 and D is 1600534782. The settled reports identify the homes.
The paired primary receipts and D’s terminal load pick D on shot zero.
These frequencies concern fresh guarded copies, with the charged 5 at E
and the neutral 4 at A, B, C or D. Their probabilities $(a,b,c,d)$
are equal on the fair release. General classical reweightings are
supplied comparisons. The [checks](test_fork_consent.py) keep both
strict collar outcomes.

## One shared answer

C retains A’s incoming load on AC and its own outgoing load. This
distinguishes A, C and outside. D uses BD to distinguish B, D and
outside. Both know the side $X$ with $x=\Pr(X=1)=b+d$, since on
this guard the two incoming loads are complementary. Their primary
entropies in nats, with binary entropy $h$, are

$$
H_C=h(x)+(1-x)h(c/(1-x)),\qquad H_D=h(x)+xh(d/x).
$$

Use continuity at empty sides. Thus C knows D’s **first variation**
at the fair reference, $\delta H_D=\ln 2\,\delta x=-\delta H_C$.
C’s primary alone cannot give the full answer. Moving $1/8$ from
D to B preserves C’s table and reduces $H_D$ by .065406.

The two trits together recover the placement exactly. Their only common
deterministic answer at full support, up to relabelling or forgetting,
is the side. Given the side, one trit is constant. Count the shared bit
once by using $H(C,D)=H_C+H_D-h(x)$. Dividing $h(x)$ between the
two sides in any **fixed** proportions preserves both first variations
at the reference. This accounting convention does not select an area.

## C’s first visit resolves the missing contrast

Use the isolated [continuing sequence](fork.py) EA, AB, then BD and
AC together. C asks its terminal load and charge at this first AC,
with no earlier release measurement. Write $p$ for the charged hop
probability from the [first-contact calibration](fork_action.py).
On a primary outside report the neutral cannot reach C from D this
soon. From B it reaches C with probability

$$
\gamma=(1-p)/4+p^2/2.
$$

If the charge stays at E, the neutral makes two fair hops. Otherwise
the charge must exchange again at AB, leaving one fair hop to C.
The charged alternatives remain orthogonal. Thus
$m=\Pr(\text{primary outside and C now holds 4})=\gamma b$ and
$d=x-m/\gamma$. Count every guarded copy. The redistribution above
increases $m$ by .031241 on the negative pilot.

C’s charged hit alone is blind to placement on visit one. Its common
probability $p^2(1-p)$ also calibrates $p$ locally given the registered
branch $.49\le p\le .50$. The derivative is at least .25 and
$|\gamma'|\le .25$. Absolute errors $\epsilon$ on this rate, $m$
and $x$ cost at most $8.1\epsilon$ on $b$ and $9.1\epsilon$ on $d$
for a fit within branch. With a charge-only detector use fresh copies
stopped at visit two instead, skipping visit one. On B and D the
hit probabilities are .217476485 and .124716515 respectively. Their
difference exceeds .09275. The joint outside-and-hit rate thus also
determines $b$ at known $x$.

**2b · Stationarity.** The [fixed-summary exclusion](Fork.lean) uses
the nonzero slope of D’s regional entropy. Its first-order argument
survives any fixed sharing above. For a common fixed-volume tangent
and a common positive area coefficient, separate saturation requires
opposite area slopes. The full joint entropy has zero slope at the
uniform reference, so that exclusion does not apply to it. Proper
volume, area and the choice of region require independent evidence.
