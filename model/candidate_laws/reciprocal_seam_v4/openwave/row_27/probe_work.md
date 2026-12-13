# Can the probe leave the source price unchanged?

**Only at launch, and matching that price costs the original phase signal.**
A second receiver comparison at the junction works with the matched launch.
At first arrival it gives the same phase for both source placements. The
two phases separate at a later stop.

[Measurements](probe_work.json) · [Replay](probe_work.py) · [Checks](test_probe_work.py)
· [Parked reference and contact map](neighbour_phase.md) · [Original source](../row_26/screening.md)

Use the same simulated releases, the same three live contacts and the same
local counts as the parked reference. The recorded geometry is from
`20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
Keep 950 vacant initially and the colour sharp at 919 on low and 917 on high.
Allow any mixture or coherent split of neutral upper and vacancy on 925,
with arbitrary parked spectators including 951. No intermediate intervention
is made. Let $d_L,d_H$ be the launch vacancy probabilities on 925.

## The work measured before each of the first three visits

On fresh copies read the sum of electric squares and the odd probability on
the upcoming contact. The price in radians per comparison is the former times
$\chi=1/108$ plus the latter times $2g=\pi/2$. Subtract low from high.
With $p=.499996271665$ from the [one-contact calibration](../row_26/screening.json),

$$
\begin{aligned}
\Delta_1 &= \chi+g d_L,\\
\Delta_2 &= \chi(1+p)+g[(1+d_L)/2-pd_H],\\
\Delta_3 &= \chi(1+2p-p^2)+g[(1-p)^2+(1-d_H)p/2-1].
\end{aligned}
$$

On each of these first visits a swap of unequal labels reaches a branch
absent before the visit. Thus the mean exchange price is $g$ times the
chance the two labels differ. On low the three chances are $1,(1/2),1$
when 925 holds an upper, and $0,0,1$ when vacant. On high the colour leaves
917 on the first visit with probability $p$, leaving the old label of 925
behind. If it stays it has a second chance $p$ to leave. Each departure
adds one electric square. Before the third visit 917 therefore holds
the colour with probability $(1-p)^2$ or an upper with probability
$(1-d_H)p/2$. Number conservation makes the two initial occupancies of
925 add incoherently in these work measurements.

Even allowing separate settings, $\Delta_2>.01389$ and
$\Delta_3<-.37649$. With a common split $\Delta_2>.40658$.
These are means for the active generator as the contacts switch.
An accounting for the work of switching would be needed to compare a whole
supported source across visits.

## Why a parked neutral cannot compensate

For the 950 and 951 even detector, the two alternatives that can interfere
start with upper occupations $(1,0)$ and $(0,1)$ on **925 and 951**.
With both sites empty no upper can arrive. With both occupied an accepted
parked outcome leaves another upper in the live junction. Its residual
record is orthogonal to the one from emission. Unread spectators cannot
increase coherence between the two useful alternatives.

For a selected colour outcome write $Z=a\bar b$ as in the parked test.
The peak to trough change of even probability as the parked phase varies is
at most $2\sqrt{d_L(1-d_L)}|Z|$ on low, by positivity of the two-arm
density matrix. The coherent one-stock split attains this bound. Matching
$\Delta_1=\chi$ forces $d_L=0$, hence zero modulation. At count two with
colour at 919 the two quadrature probabilities differ by .5. Even allowing
$10^{-5}$ absolute error per rate they differ by at least .49998.
The emitted rate bounds $|Z|\le\sqrt{.25001}$ since parked survival is at
most one. Thus $d_L>.494$ and the extra launch price exceeds .387 radians.

## A receiver that permits initial balance

Emit at 925 on every trial and leave 951 vacant. At the stop compare
the upper at **950 against 917** on their own link. For amplitudes $a,b$
in that order with the other site vacant, the calibrated analyser scores
$|a+zb|^2/2$ at $z=1,-1,i,-i$. Sum over the other records and give zero to
all misses. Half the real and imaginary differences recovers the complex
overlap. This reference moves.

At count two the upper must have hopped on visit one. Its chance is 1/2
on low and $p$ on high. The second visit then acts on upper and vacancy
with hop and stay amplitudes $(1+i)/2$ and $(1-i)/2$. The overlaps are
$i/4$ and $ip/2$, both at phase $\pi/2$. At count five the readings give
a high minus low phase of **+.13459 radians**. The corresponding parked
differences are −.78540 and −.21030. This changes both preparation and
receiver. None of these phases by itself identifies a change in proper
clock rate or the trajectory of light.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
python -B -W error -m "$p.probe_work"
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_probe_work"
~~~
