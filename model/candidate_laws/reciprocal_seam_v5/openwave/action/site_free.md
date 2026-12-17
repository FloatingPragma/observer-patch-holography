# What two moving charges tell us at one fixed exterior

**2a · Two measurable contrasts.** On the [four-home World line](cut_modes.md)
put **two** lowers among neutral uppers and keep the same six positives
outside. Two differences of exchange energies cancel every price assigned
separately to a site, even one chosen after seeing the exterior. They give
**0 and .011789255** in exchange units. The first bounds curvature of
the electric coupling across three spatial modes. The second detects an
interaction that no choice of the individual prices can reproduce.

[Native trials and reconstruction](site_free.py) · [Rates](site_free.json)
· [Checks](test_site_free.py) · [Single-charge ambiguity](cut_modes.md#one-forecast-a-control-and-an-ambiguity)

**2b · Registration.** Use the same echo survey, parked branches and v5
Level 202 job `20261216-v5-r13952-02`, shot 0, manifest SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
Add 1597150000 to 1115, 1113, 1118 and 1106 for seats 0 to 3.
**Observer 0** occupies seat 2. Park $(1,2,1,2)$ positives respectively.
These supplied, isolated follow-ups use the three registered contacts in
order 0–1, 1–2, 2–3. Only the four line homes are released. Use a fresh
copy at every stop, with no intermediate measurement. End homes count
one visit per list and inner homes two. No physical duration is inferred.

## Reading six energies without a phase standard

Denote by $xy$ the two seats carrying label 5, all others 4. On edge $j$
the rightward field is $E_j=\sum_{i\le j}(n_i-3[i\in xy])$ in thirds,
with $n$ the parked counts. The [registered release](../../SPEC.md#release-and-detection)
acts on six alternatives. Allow any shared diagonal $U$ in exchange units.
The generator on each visit is $g(I-P_j+\operatorname{diag} U)$, where
$P_j$ swaps seats across the active edge. This is the
[contact action](README.md#action-fixed-by-the-registered-contacts) with
the field eliminated. The inverse assumes this form, the same positive
short exposure on all three contacts and the same price during waits.

* Start at $1y$ for $y=2,3$. Seat 0 asks for a lower after its first
  visit. Use sharp 45 or strict 06 on the first pair. The primary turns
  the latter into $(|1y\rangle-|0y\rangle)/\sqrt2$ with dressed fields
  for either private record. Both guest positions give sharp $p=.49996645$,
  strict $a=.50884135$. As in the [two-order test](pair_range.md),
  $t_y=(a-1/2)/p=(U_{0y}-U_{1y})/2$. These four rates alone determine
  the first invariant $I=(t_2-t_3)/9$, even if the exposure differs
  between guests but is shared within each comparison.
* Recover $g=\arcsin(\sqrt{p(1+t_2^2)})/\sqrt{1+t_2^2}$ on the
  stated branch. For a sharp hop invert
  $p=g^2\operatorname{sinc}^2(g\sqrt{1+h^2})$ for the absolute
  half-difference $|h|$. Start at 01 or 23, so the first exchange acts
  on identical labels. At their shared visit, seats 1 and 2 measure
  the respective 23→13 and 01→02 hops, both .49969808. From 03
  read the **joint** 02 probability .25000000 after one list.
  Divide by $1-p_3$, with $p_3$ the first sharp 13→03 rate.
  The denominator is the probability of retaining the left lower on 03. In this
  branch the middle pair is identical and the only remaining move
  is 03→02. No path is measured or dropped.
* Call the three signed half-differences $a_1=(U_{01}-U_{02})/2$,
  $a_2=(U_{23}-U_{13})/2$, $a_3=(U_{03}-U_{02})/2$. In pair order
  01,02,03,12,13,23 the levels are therefore
  $2(a_1,0,a_3,-t_2,a_3-t_3,a_3-t_3+a_2)$, up to a scalar.
  From 01 seat 3 reads .696512 after its third visit.
  Propagating all eight possible signs selects $(+,+,-)$, with
  every other prediction below .653.

**Held reading.** Use strict 06 with the other lower at 3. On its
eighth continuing contact observer 0 reads a lower with probability
**.70452722**, as predicted to within $10^{-11}$ from the six levels.
An extra unread copy of the first outgoing field before release
gives .52249083.

## Exactly what a site price can hide

Write $U_{xy}=W_x+W_y+E^T K E$ with a real symmetric matrix $K$.
The $W_i$ can depend on the entire fixed exterior. Expanding gives

$$
 I=(U_{02}-U_{03}-U_{12}+U_{13})/18=K_{02},\qquad
 J=(U_{01}-U_{02}-U_{13}+U_{23})/18=K_{01}+K_{11}+K_{12}.
$$

Indeed each lower contributes $-3[i\le j]$ at cut $j$. Only the
bilinear product of their two field contributions survives. The six
prices contain exactly two independent such contrasts. The four columns
$[i\in xy]$ have rank four and include the constant in their span.

Let $D$ take successive differences of seat values. Every addition
$D\operatorname{diag}(b_i)D^T$ to $K$ changes the price by
$\sum b_i(n_i-3[i\in xy])^2$, a constant plus one-site terms. The
four additions are independent by their off-diagonals and then the
end diagonals. They exhaust the ambiguity since $I,J$ are independent.
More generally the correction $-b_i(n_i+q_i)^2$ at each site cancels
the change **on every word**, including neutral controls, if the price
can depend on the local charge and its exterior account. No sequence
of the same full turns or sign readouts separates identical generators.
This equivalence concerns total release phase. A separately calibrated
payment for just the field term is outside the comparison.

## A threshold test with no fit to its location

For a coupling depending only on $L=DD^T$, the three eigenvalues are
$2-\sqrt2,2,2+\sqrt2$ in inverse squared echo-link units. Write its
exact interpolant on these modes as $f(\lambda)=a+b\lambda+c\lambda^2$.
Then $c=I$ and $a=J+2I$. An arbitrary slope $b$ survives, even a
positive one. The [rising control](cut_modes.md) would halve $a$ and
fails even with free site prices.

For a more restricted test allow an arbitrary affine part and add any
finite positive superposition of $\lambda/(\lambda+\mu)$ with $\mu>0$.
The end entry of $(L+\mu I)^{-1}$ is $1/\det(L+\mu I)$. Thus
$$
 I=-\int \frac{\mu}{\prod_j(\lambda_j+\mu)}\,d\nu(\mu).
$$
In the exact v5 law the two first-contact rates coincide for the two
guest settings since link 0 alone changes price and has the same input.
Thus $I=0$ excludes every nonzero contribution of this form. Adding
weight .01 at $\mu=2$ gives $I=-.02/56$ despite arbitrary site offsets.
At finite precision, the contribution to the extreme mode difference
from poles with $\mu\le2+\sqrt2$ is at most
$2\sqrt2(4+\sqrt2)|I|$ by subtraction. Very high poles can imitate
a linear response. Opposite weights can cancel. This tests a specified
instantaneous quadratic family. No physical momentum, lightest charged
threshold or running coupling is thereby identified for OW-23.

## Error budget

For absolute error $10^{-7}$ per rate, $t_2,t_3,g$ have errors below
$2.1,2.1,2$ times that allowance. Hence $|I|<4.7\,10^{-8}$ and the
pole contribution above is below $7.2\,10^{-7}$. All sharp rates,
including the inferred last hop, exceed .4996. Use the
[sinc derivative bound](cut_modes.md#sensitivity) and $3.1\,10^{-7}$
for the error on the joint ratio. Magnitude errors for $a_1,a_2,a_3$
are below .00003, .00003 and .00015. Thus $J$ has error below
.0000067. The largest level error is below .000361 in the displayed
gauge. Subtract the identity from the exchange term. Each generator
then changes in norm by at most $.786(.000361)+1.18(2\,10^{-7})$.
Telescoping up to twelve visits gives probability error below .0035
including detector error. These are resolution requirements on predicted
probabilities, without a finite sample claim.

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.action
.venv/bin/python -B -W error -m "$p.site_free"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_site_free"
~~~
