# What fixes the number of turns in a contact?

**OW-23 and OW-15 · 2a.** The [rotation](rotation.md) measures an
endpoint map. Within the common exchange and electric action, **six
sharp rates** rule out every extra frequency branch with the first
contrast below 100,000 turns per visit. Two contrasts admit a high
branch that fails on the third. Outside that action family, different
local interpolations reproduce **every** full-visit operation exactly,
including relative phases.

[Calculation](lifts.py) · [Rates and surviving branches](lifts.json)
· [Interval and simultaneous-gate checks](test_lifts.py)

## Finite calibration without the short-branch prior

**2b.** From the [seven-receiver World pair registration](../row_04/PAIR_WINDOW.md)
take the lexicographically first short pair of each absolute charge
contrast $q=1,3,4$, in thirds. The first homes 1510291373, 1511135852
and 1510635666 count switches at their first two local visits on
separate copies. The [simulated banks](../row_04/pair_window.json) use
zero internal field and fixed exteriors on Level 202 v5 job
`20261216-v5-r13952-02`, shot 0, manifest SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
Use the [simultaneous allowance](pair_spectrum.md) .000000175 per
frequency. Assume common coefficients **per visit**, including common
exposure. No physical duration or spatial conversion enters.

In the [registered form](../../SPEC.md#release-and-detection) let
$w_q^2=g^2+q^4χ^2/4$, with magnitudes unknown.
At count $n$ the switch rate is $(g\sin(nw_q)/w_q)^2$.
Write $p,y$ for the two rates on each pair. The gap in turns per visit
has all possibilities
$$
 x_q=w_q/π=m_q+s_q h_q,\quad
 h_q=\arccos(y/(2p)-1)/(2π),\qquad s_q=±1,\quad m_q\in\mathbb Z.
$$
Use the contrast-4 amplitude to recover
$K=(χ/g)^2=[1-y-(1-2p)^2]/(256p^2)$.
Then $d=x_3/x_1-1=\sqrt{(4+81K)/(4+K)}-1$.
For $0<x_1≤10^5$ the interval check gives $0<d x_1<139$.
Since $h_1,h_3$ are below half a turn, $j=m_3-m_1$ must be in
$0,\ldots,139$. Each $j$ and sign choice confines $m_1$ to the
integers in
$$
 (j+s_3h_3-s_1h_1)/d-s_1h_1.
$$
Finally $x_4^2=(255x_3^2-175x_1^2)/80$ must give an integer
$x_4-s_4h_4$. Applying these necessary conditions with 128-bit Arb
intervals leaves only $m_q=0,s_q=+1$ on all three. The registered
values satisfy all six bands. Thus in this range the
[short-branch magnitude bounds](pair_spectrum.md) apply.
The sharp probabilities leave signs open.

**Control.** Set $x_1=11161-h_1$, $x_3=11176+h_3$ at the observed
centres. Solving for the two squared coefficients gives magnitudes
35061.92 and 413.35. All four rates on these two pairs miss by less
than .000000051. The two contrast-4 errors exceed .43 and .74.

The cutoff is a hypothesis. [Three ideal probabilities](three_rates.md)
on two pairs remove it for exact predictions in the same family. The
[balanced comparison](README.md#action-fixed-by-the-registered-contacts)
just above the action uses an additional balanced contact and ideal
rates. With nonzero margins, simultaneous recurrence always allows
arbitrarily large common multipliers. For a finite list of eigenphases,
partition their product circle into small boxes and subtract two
integer multiples in the same box. This gives either unbounded near
returns or an exact period. Add a return to one and rescale both
coefficients. Every fixed finite set of visits then approaches the
original answers.

## An exact ambiguity even with different schedules

Keep the v5 operation at every full visit. To test what its records
force **between** visits, relax the common two-coefficient assumption.
On each active edge select the 45/54 order blocks where the two possible
squared link readings are 0 and 9. In low/high order let $X$ be the
dressed swap and $Z=\mathrm{diag}(1,-1)$. The high eigenprojector is
$$
 P_e=\tfrac12[I-(gX+d_0Z)/\sqrt{g²+d_0²}],\qquad d_0=9χ/2.
$$
Set it to zero elsewhere. The selection is unchanged by swapping.
Each projector commutes with the active generator on its own link,
with the other disjoint turns and with every spectator electric price.
They commute with each other. Consequently replacing the interpolating
generator $H$ by $H+2πm\sum_e P_e$ for an integer $m$ leaves
$\exp(-iH)$ unchanged, including the scalar phase. Equality holds
layer by layer, even when successive layers do not commute.
Waiting, changing the number of complete visits, controlling a visit
against idle, and adaptive endpoint measurements cannot separate these
interpolations. The [registered generator](../../SPEC.md#release-and-detection)
is specified. This is a counterexample to inferring it uniquely from
endpoints, not a second v5 generator.

The test uses all 45 orders of two 5s among eight 4s on the isolated
[World ten](../baryons/GUIDE.md), initially at seats 3 and 7 with
zero internal fields, held exterior and shortcut parked. The test
indexes seats in path order, a permutation of the owner labels. It checks
every full layer, including two simultaneously active projectors.
A **supplied** half-duration shutter on the zero-field 45 pair would
give .146425 versus .850768 for $m=0,1$. The $m=2$ alternative still
agrees there. Any finite rational time grid admits a common multiple
of its denominators. The existing paired visits do not implement
these fractional shutter readings.

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.action
.venv/bin/python -B -m "$p.lifts"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_lifts"
~~~
