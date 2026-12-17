# Three distinct tags and a charge profile on the same releases

**OW-13 · 2a.** Start from [OW-14's flat layouts](../row_14/UNIFORM.md).
The same terminal reports that give N a positive core and negative
rim exclude independent colour fragments at the delayed stop. P
passes the colour test too. **Counting tags alone fails** since a
mixture of independent fragments gives even more hits.

[Calculation](split_tags.py) · [Rates](split_tags.json) · [Tests](test_split_tags.py)

## What the holders compare

**2b.** Use the [ten named homes](../baryons/GUIDE.md) in the
[seven-receiver World](../world/README.md), v5 job
`20261216-v5-r13952-02`, shot 0, manifest SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
The archive registers the appointments. These are simulated follow-ups
with supplied preparation, isolation, activation and terminal settings.

Park 4 on N or 5 on P at seat 9. Uniformly choose among the 252
layouts on seats 0–8 with six positives and weak stocks 455 or 544
respectively. Put the positive ranks 123 and 456 in separate
alternating triples. Keep cumulative links joint, exterior blank,
faces and shortcut held. All singles give one primary tape.
Count A (6,2), B (7,1,5), C (4,0), D (3) by left seat, including
matched waits. At **any base count** add the sum of twelve independent
uniform draws on 0…262143 in whole sweeps. Draw anew per trial.
Read all nine labels once in a common chart and score every attempt.

* $H$ requires two positives and one weak in each fixed group 0–2,
  3–5, 6–8. $K$ counts colour matches on positive rank pairs 12,
  34, 56. $T$ requires all three matches. On $HT$ each group then
  carries a different repeated name and +2 or −1 thirds.
* Score $Z_0=12T-3K+1$ and $Z=H Z_0$. For any product of two
  alternating triples, one or three pairs straddle the division.
  With $j$ such pairs the expected $K$ is $j/3$. For one, $T=0$.
  For three, independent permutations match with probability $1/6$.
  **Both scores average to zero** even when the division varies
  with layout, delay or hidden classical information.

Within the [signed space](COLOUR_GUARD.md) this covers all products
across any division of the six colours, including mixtures after
resolving layout. Indeed SU(3) invariance of a product requires both
factors invariant since SU(3) has no nontrivial character. Its centre
forces three ranks per side, leaving only the alternating tensor.
Every decomposition supported in this space remains inside it.

| Per attempt at every delayed base count | $HT$ | $Z$ | $Z_0$ |
|---|---:|---:|---:|
| N | > .014 | > .00366 | > .01430 |
| P | > .017 | > .00129 | > .00646 |
| Uniform mixture of all ten splits | 3/140 | 0 | 0 |

The control stays maximally mixed since the ten projectors sum to
twice the five-dimensional identity. There $H$ averages $9/28$ and
four of the ten splits admit triple matches. Coherent equal layout
amplitudes can give positive scores even with the N profile reversed.

Use the [same sweep error](../row_14/UNIFORM.md#finite-bound-and-replay)
below .000121 in trace norm. Both score operators compressed to the
signed space have norm at most one as checked below. The table allows
.00013 including rounding. Further errors below .001 per mean score
preserve both signs. No sampling precision is assumed. The receipt
lists $H,HT,HK,Z,Z_0$ in hundred-millionths, delayed offsets before
A through D with the three [OW-14 preparations](../row_14/uniform.json).
The existing undelayed window 27…128 also passes at **all 102 stops**
per arm, with all five shell signs, $HT>.00811$ and $Z>.00264$ under
$10^{-6}$ numerical allowance.

**Why the delay matters.** Both finite sweep unitaries return jointly
arbitrarily near identity. In arbitrarily fine boxes of the combined
phase torus two arbitrarily distant powers occupy the same box.
Subtract their exponents. Thus arbitrarily late fixed stops approach
the flat split launch with $T=Z=Z_0=0$. See [simultaneous recurrence](../row_04/TREE_RETURN.md).
The delayed guarantee applies to ensembles, never to every draw.

## A two-count test at matched mean prices

After B the unrestricted mean $Z_0$ is **5/84** on both arms.
Each layout transfer is fixed by the initial and final label-type
counts on each side of a cut since each edge fires at most once.
Only positive-positive encounters change the colour tensor. Up to
phase their gate is $(I+iS)/\sqrt2$ with $S$ the swap. Within a
determinant a swap only gives a sign. A lone crossing gives the
ordinary readings of the half-mixture of two real determinant products.

Only the first four seats all positive allow A to exchange ranks
34. Their probability is $\binom52/\binom96=5/42$. B then exchanges
23. Other positive pairs on these starts can involve only 56.
The [integer test](test_split_tags.py) gives mean $K=1/6$, $T=0$,
hence mean $Z_0=1/2$ on $(I+iS_{23})(I+iS_{34})/2$ applied to the
two original determinants. Other starts have at most one crossing.

On matched controls 1557804672 and 1557804864 copy the bit “both
positive and even” after A, keeping both answers. For two positives
this replaces the coherent exchange by the half-mixture of stay and
swap. B then gives zero mean $Z_0$. The replay checks identical final
layout laws per incoming layout and unchanged individual odd rates
.694444, .654762, .615079 before B in layer order. The bit commutes
with the A generator. Thus the two mean layer prices including electric
waits agree. This excludes inferring the correlation from those prices.
Detector and memory costs are outside the comparison.

## Optional test without assuming singlet preparation

Give each group its own independent uniform choice among the ordinary
basis and three bases $3^{-1/2}\exp(2\pi i(aj^2+bj)/3)$ indexed by
$b$, one basis per $a$. On these extra trials count three within-group
matches regardless of repeats between groups. The four pair equality
effects sum to identity plus swap by integer phase summation. Thus
$H(32T-3K+1)$ measures the mean of

$$L=H(4P_1P_2P_3-\tfrac32\sum_iP_i+1)$$

with $P_i$ the three even projectors. This preserves the singlet
and has maximum eigenvalue one. On the singlet it equals compressed
$Z$ and the only eigenvalue below −1 requires one odd and two even
pairs, absent there. The tests verify both identities on all columns.

Any product across any cut obeys $\langle L\rangle\le 2r$ for weight
$r$ outside the singlet. For a normalized singlet, a marginal eigenvalue
above one half would force an invariant ray by uniqueness, hence a
determinant. Except on 3+3 cuts this is impossible, giving $r\ge1/2$
for products by the Schmidt bound. On 3+3 the singlet projection
of a product has determinant-product coefficient of modulus $a=uv$
from the local overlap moduli $u,v$. In the orthogonal singlets
neither side has a determinant component, so the same Schmidt bound
applies. Thus the orthogonal singlet part has norm
$b\le\sqrt{(1-u^2)(1-v^2)/2}\le(1-a)/\sqrt2$. The determinant
product scores zero. The singlet contribution is at most
$2ab+b^2\le1-a^2-b^2=r$, and the remainder at most $r$. Average
over layouts and mixtures.

Use [two common settings](COLOUR_GUARD.md) separately for balance
failure sum $W$. With upper $W\le.0001$, products require
$\langle L\rangle\le 2W/(1-1/\sqrt3)<.0005$. Both delayed predictions
exceed this even with .0005 additional error on the measured mean.
These calibrated analysers are supplied. The tags identify present
groups. Entangled fragments can separate. No trajectory, binding
threshold or rest mass follows.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_13
python -B -m "$p.split_tags"
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_split_tags"
~~~
