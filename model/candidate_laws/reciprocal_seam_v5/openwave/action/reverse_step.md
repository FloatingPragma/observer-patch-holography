# Can a two-tag measurement predict one tag's return at a different fork?

**2a · Signed interaction.** Yes, if reversing a link transition reverses
its electric price difference, including during a wait. The third
**sharp** return bin tests this even when the first two agree. The
prediction uses the [four-home endpoint probabilities](feedback.json)
only, with no value for $χ$ and no fit to the fork.

**2b · Matched events.** Both follow-ups use v5 Level 202 job
`20261216-v5-r13952-02`, shot zero, manifest
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
The [first guide](feedback.md) counts end visits at 1597151118 and
1597151114. At [fork 204](../row_27/TWO_PORT_PLAN.md), 1600534730
and 1600534731 (A,C) count their shared contact. Use the stored
[simulated trials](../row_27/two_port.json), with all earlier hits,
later hits and misses scoring zero. The apparatus, held exteriors,
matched exposure per turn, calibrated launch phases and isolation
are supplied. No elapsed-time equality between the two clocks follows.

The first guide measures $a,M$ for a cut change $0→±4$ and $a_0,M_0$
for equal charges. At the fork a single 1 among 5s takes the outer
field from **4 to 0** on one side and from 2 to −2 on the other.
These cut readings are tested separately. A common even link price
gives the reversed difference and zero respectively. The same
argument holds for different active and idle price functions provided
each transfers across guides.

For the real exchange $g(I-X)$ with $g=π/4$, subtract the entrance
electric scalar. Reversing the diagonal difference gives the active
turn $U_-=-i Z\overline U_+ Z$, where $Z=\mathrm{diag}(1,-1)$.
Indeed the two generators sum to $2gI$ after conjugating one by $Z$.
The idle phase conjugates. Thus the fork uses
$$
a_-=-i\bar a,\qquad M_-=-\bar M .
$$
These are coefficients of the [eliminated channel](feedback.md).
They transfer through the change from two tags to one because either
hidden excursion takes two active turns and a single intervening wait.

Write $r=(1-i)/2,t=(1+i)/2$. For a wing with coefficients $u,v$
the first three return amplitudes are
$$
r,\quad t^2u,\quad F(u,v)=t^2(ru^2+v).
$$
The third has one near stay or a far excursion. The [joint
turn](../row_27/reciprocal_port.md) gives the sum port at C for a
positive launch and A for a negative one. Its third-bin probability is
$|F(a_0,M_0)+F(a_-,M_-)|^2/4$. The control carries the positive
difference unchanged. Both sharp ports agree through visit two
because $a_0=r=-i\bar r$ and $|r±a|=|r±a_-|$.

| Third-bin comparison | Per trial |
|---|---:|
| Signed transfer | .041736 |
| Unchanged sign | .021041 |
| 44021 + 43490 + 43579 hits, three banks of $2^{20}$ | .041672 |

The [interval test](test_reverse_step.py) allows .0001 absolute
error per endpoint probability and bounds each prediction error
by .001. For this one pooled statistic the independent-draw Hoeffding
bound at .0017 is below $3·10^{-8}$ including bin rounding. This is a
retrospective transfer check on disjoint records. A quadratic price is
not singled out. The result checks signed transfer on this field
step, without identifying a scale-dependent coupling, a rest energy
or a gravitational delay.

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.action
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_reverse_step"
~~~
