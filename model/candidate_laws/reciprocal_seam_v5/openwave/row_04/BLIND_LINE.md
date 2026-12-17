# A blind check on three complete lines

**2a · OW-04.** The [neutral experiment](VACANCY.md) predicted a
silent electric link or a detectable charge mismatch. A separate
screen, fixed before opening these terminal placements, kept three
lines. **All three are charged**. Their fresh first electric hit has
probability .24999814, conditional on acceptance. The neutral rates
cannot be assigned to these lines. Nevertheless the same terminal
question, “is L empty?”, distinguishes unmarked exchange from copying
only L on **every eight consecutive visits**, however late. At least
one frequency differs by more than .05.

[Screen and exact primary calculation](blind_line.py) ·
[Three extracts and stage totals](blind_line.json) ·
[Independent dynamics and interval checks](test_blind_line.py)

## What was held back?

**2b · Registration.** Level 202 job 20261216-v5-r13952-02, seed
2026120202, shot zero, [manifest](../../cloud/receipts/level202-r13952/manifest.json)
SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
Use the first 262,144 material indices from key 1,590,000,000 inclusive,
intersected with the [seven journals](../../research/holography/receivers/README.md).
The rule was sent for internal comparison before this bounded check.
This is a holdout within an existing archive. Neither a new shot nor
an independent preregistration is claimed.

* 261,490 centres were shared. Of these 251,580 had two or more offers
  and shared last neighbours L then R. Require that both L and R
  finish their lists on their own contact with C. This kept 57,197.
* 33,688 offered two singles at L–C. Of these 3,644 offered total one
  at C–R. All were lines with every exterior neighbour shared. Three
  passed the additional check of a terminal double at each enrolled exit.
  No L,C,R terminal load or label, current or release response selected
  these cases. The receipt retains the counts and a digest over one
  stage byte per centre including all rejects. Overlapping candidate
  tests need no assumption of statistical independence.

The 33 predecessor homes admit all four charts at all seven receivers.
Here a line means an enrolled contact path. On the second path L and
R have identical opening counts and projected coordinates in all 28
views. Their origin names distinguish them. On the first and third
paths the three projected positions are distinct in every view.

Separate primary receipts give the local orders, sharp loads and
charges. On each line, repeat from its own sharp inputs and zero
initial links. The table includes every failing start in the
denominator. These acceptance probabilities describe fixed lines, not
the prevalence of eligible triples.

| L, C, R | Exterior neighbours | Shot LCR | Earlier offers including the tests | Fresh acceptance |
|---|---|---|---:|---:|
| 1590027782, 1590027788, 1590027791 | 1589979401, 1590027783 | 103 | 13 | 7/256 |
| 1590076213, 1590076202, 1590076203 | 1590076205 | 130 | 4 | 1/4 |
| 1590174263, 1590174260, 1590174248 | 1590174261, 1590174262 | 120 | 13 | 11/128 |

On fresh trials the first line needs just the two exterior double
reports. The second needs only the one exterior double report. Its
neighbour 6205 must take a double from 6207 and keep it against C,
two fair choices. The third needs two singles entering L–C and the
double at 4261. The tests minimize over conjunctions of the screen's
input and exterior checks on each fixed preparation. Even though an
exterior check can be reported later, neither L nor C nor R has any
further primary visit after its last listed contact. The checks cannot
bias the final C–R choice. There is no need for a shared clock origin.

## Charged prediction

Write $k=3,3,2$ respectively. The exact primary replay gives
$1k0$ and $10k$ with equal conditional weights. Both positive labels
have charge +1 in thirds. Orient the two internal fields from C.
They start the release at $(0,0)$ or $(0,-1)$ respectively. Thus on a
fresh copy L sees a change on its first continuing contact half as
often as a unit-charge hop succeeds. For $g=\pi/4$ and
$w^2=g^2+1/216^2$ the rate is $(g\sin w/w)^2/2$. This rejects the
neutral calibration, given the registered exposure and pricing.
The archive supplies no continuing visit.

Keep both enrolled contacts in order C–L then C–R. L counts one
active visit per period, C counts two. Use fresh terminal readings.
At period two the vacancy rates at L are .437475 freely and .312499
with an unread occupancy copy at L after each period, within .000001.
An observer reading only the number of vacancies always gets one.

## Why a finite observation window works at every age

Order the basis by the vacancy L,C,R. The two different colours can
occur in either remaining order. Exchange of the colour names commutes
with the [v5 law](../../SPEC.md#release-and-detection) and with L's
question. Thus the sharp inputs average symmetric and antisymmetric
colour sectors equally for this measurement. In either sector the
initial vacancy matrix is $M=\mathrm{diag}(0,1,1)/2$. Its fields by
position are $(1,-1),(0,-1),(0,0)$. With $d=1/108$ the electric term
is $d\,\mathrm{diag}(2,1,0)$. Add $g(I-X)$ on the two active vacancy
positions and either $0$ or $2g$ on the spectator position where the
two colours meet. The tests check both blocks against the six-word
kernel on both launches of each line.

Let $V_+,V_-$ be the period matrices. If $J$ reverses the line and
negates the middle coordinate, the negative-sector first generator
is $2(g+d)I$ minus the reflected positive-sector second generator.
The other pair obeys the same relation. Hence
$V_-=e^{-4i(g+d)}J V_+^{-1}J$. The two contributions to L's
vacancy probability are therefore
$(1-|(V_+^n)_{hh}|^2)/2$ for $h=L,R$, averaged equally.
**The frequency differences coincide and their coefficients add.**

Here is the finite error bound. At $d=0$, $V_+$ has the
[neutral spectrum](VACANCY.md) $1,z,-\bar z$, $z=(\sqrt7-3i)/4$.
Both ends have weights $b=(1,1+1/\sqrt7,1-1/\sqrt7)/3$.
After dropping a common phase, the change per layer has operator norm
at most $d$ by integrating the difference of unitary evolutions.
Thus the period changes by at most $1/54$. The three unperturbed roots
have spacing above .82. The residual of each perturbed eigenvector
against the unperturbed unitary puts its root within $1/54$ of one
root, one per disk by continuity. Projecting onto the other two
eigenspaces gives norm at most $(1/54)/(.82-1/54)<.024$.
This bounds the difference of rank-one projectors, hence the change
of each weight.

Over eight consecutive period ends subtract **any** constant and set
the fourth sample at relative index zero. Freeze the phases there.
For each of the six off-diagonal terms, use the neutral frequency
ratio for the relative indices $-3,\ldots,4$. Each ratio changes
by at most $1/27$ and absolute coefficients sum to at most $1/3$,
so the root-mean-square error is at most $\sqrt{5.5}/81$.
The normalized Gram matrix of the six neutral ratios and the constant
over eight samples exceeds $.62I$ by the seven leading minors.
Putting $u_i=b_i-.024$, each directed coefficient has magnitude
at least $u_i u_j/2$. Thus the true root-mean-square distance
from any constant exceeds

$$
\sqrt{.62\sum_{i<j}(u_i u_j)^2/2}-\sqrt{5.5}/81>.06 .
$$

In particular the range exceeds .12 by taking the midrange.
For the copied control, in each sector erase only L's off-diagonal
entries after every period. The Frobenius distance from $I/3$ is
below .01 by period ten, verified with complex interval arithmetic,
and cannot increase. Subtracting $1/3$ above proves the .05
separation on every later window. The exact same comparison at
stops 2, 4, 8 and 10 covers every earlier window. Absolute errors
below .025 per conditional frequency preserve at least one difference.
Scoring every failed start as zero, the respective gaps exceed
7/5120, 1/80 and 11/2560 per start on the three lines.

**Limit.** These are controlled repeat-trial predictions. The exterior
doubles establish the complete eligible component. They do not start a
release, guarantee an energy supply or extend the primary clock. The
continuing schedule, fixed exterior, matched preparations and readings
are supplied. This tests motion within that component and gives no
self-binding or physical lifetime outside it.

From RER with project dependencies run

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_04
python -B -m "$p.blind_line"
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_blind_line"
~~~

For an optional mounted check compare `extract()` with the JSON. It uses
the indexed [seven-way join and contact index](../../research/holography/receivers/contact_files.py)
and material rows, checking the manifest without rehashing full arrays.
