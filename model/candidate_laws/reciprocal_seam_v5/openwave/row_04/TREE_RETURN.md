# Does a waiting link keep its phase?

**OW-04 · 2a.** A charge return tests two things that a pair alone
cannot separate. Which way does the electric phase run relative to
exchange? Does a link keep accumulating it between contacts? With the
short-branch pair calibration, six simulated counts on three paths
together put the waiting rate between **.904 and 1.061** times the
active rate. One extra record also leaves a detectable difference at
arbitrarily late stops on a finite tree.

[Calculation](tree_return.py) · [Receipts](tree_return.json) ·
[Checks](test_tree_return.py) · [Finite bounds](TreeReturn.lean) ·
[Independent two-detector calibration](WAIT_CLOCK.md) ·
[Related World replay](https://ldc.floatingpragma.ai/v5/?mode=world&view=replays&study=third-observer)

## Which histories enter?

**2b.** Use the [twelve complete paths](FIELD_SITES.md) of the Level
202 v5 [manifest](../../cloud/receipts/level202-r13952/manifest.json),
`20261216-v5-r13952-02`, shot 0, SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
All seven receivers agree on the names of the 38 active positions and
40 surrounding barriers in each of four [World charts](../world/README.md).
The opening counts register positions. Load and link reports supply
the initial charge profile. The release trials are simulated follow-ups.

At home $h$ a distinct charge differs from the common background by
$q=1,3,4$ thirds in magnitude. Each other single has the same stock
4 or 5. Internal fields start at zero. Every enrolled exit ends at
a double. Hold the exterior fixed and repeat the complete contact
list in priority order with disjoint visits grouped into $L$ layers.
Each holder counts one continuing write per layer, including waits.
After $n$ lists the home has made $nL$ writes and $nm$ active visits,
where $m$ is its degree. On each fresh sharp launch the holder asks
only whether the distinctive charge is back at the chosen stop.
Preparation, isolation, activation, work and terminal detectors are
supplied. The free arm includes no steering.

## Predict the second return locally

**1 → 2a.** On any finite tree in this class, moving a charge across a
cut fixes the change on that link. The only nonzero fields lie along
the unique path from $h$ to the current position. The [release
rule](../../SPEC.md#release-and-detection) therefore assigns
$\chi q^2$ per edge of that path per layer. The single marker is
conserved. Each possible hidden tag colour gives the same charge
calculation. See the [field reduction](FIELD_RELEASE.md).

Set $d=\chi q^2/2$, $r=\sqrt{g^2+d^2}$ for exchange coefficient $g$.
At a contact, factor out the phase already owed at the end nearer
$h$. The amplitude to stay at that end is $a$ and to cross in either
direction is $b$, where

$$
a=e^{-i(g+d)}(\cos r+i d\sin r/r),\qquad
b=i e^{-i(g+d)}g\sin r/r .
$$

Write $k_j$ for the degrees of the neighbours of $h$. At the second
list end the home probability is

$$
P_h(2)=|X+\sum_j Y_j|^2,\qquad
X=a^{2m},\qquad Y_j=b^2 a^{m+k_j-2}e^{-2id(L-1)} .
$$

Every edge occurs once per list. A first-list excursion through two
edges would have to retrace them in reverse order in the second list,
which is impossible. Only staying throughout ($X$) or crossing to one
neighbour and back ($Y_j$) can contribute. In the latter case the
other $m-1$ home contacts and $k_j-1$ neighbour contacts must all be
stays. The intervening $L-1$ writes see one occupied link waiting.
Later returns can depend on more distant contacts.

A copy of the yes/no home answer at the **end of list one** gives
$|X|^2+|\sum_jY_j|^2$. Copying the exact position instead gives
$|X|^2+\sum_j|Y_j|^2$. Neither answer is read. Suppressing the electric
term of each waiting link deletes only the final exponential in $Y_j$.
The tests compare these calculations with full generators on 32
compatible sectors and check the free formula on 19 neighbour-degree
multisets, three orders and three contrasts.

## Against existing counts

Take the [independent pair calibration](../action/pair_spectrum.md)
from visits 1 and 2 on 1510291373–1510291365 and 1510635666–1510630497.
Use common exposure, $g>0$ and the short frequency branch. The magnitudes
are $.785398182\pm.000000266$ and $.009259188\pm.000000701$ respectively
for $g$ and $\chi$. An isolated pair gives no relative sign or waiting
rate. Fix the v5 choice for this forecast. Compare retrospectively with
the sharp trials from the [third-home study](FIELD_FORECAST.md).
Five paths occur twice with separate draws. These are 17 banks on
twelve paths. Each bank uses 262,144 copies.

| Home | Predicted | Observed | Copy home bit | Copy position | Active links only | Reverse electric sign |
|---|---:|---:|---:|---:|---:|---:|
| 1512738930 | .129996 | .129921 | .375003 | .375003 | .127647 | .120105 |
| 1573534092 | .239515 | .239532, .241058 | .562023 | .312500 | .264794 | .414697 |
| Banks outside .0047 | 0 | — | 17 | 17 | 9 | 15 |

The largest error is below .001765. The five-home path with degrees
$(2,2)$ has an exact sign ambiguity. There $Y_j/X=(b/a)^2 e^{-4id}$,
which conjugates on reversing $d$. On the tested paths the tag can
be at most two edges from home. Subtract the midpoint of the price
range. The generator perturbation per layer has norm at most
$2|\Delta g|+q^2|\Delta\chi|$. At most one exchange acts on a given
marker position. Integrating the unitary difference over $2L$ layers
and bounding the change of a squared amplitude gives at most $4L$
times this norm, below .00015. Copying is a common isometry on a
larger system, so the bound still holds. The four pair rates use
$2^{48}$ copies apiece. The [calibration](../action/test_pair_spectrum.py)
and binomial Hoeffding bounds allow failure .0001 for those rates
and .0009 for the 17 returns with sampling allowance .0045.

## A clock comparison from the same detector

Give a waiting link $\lambda$ times the active electric rate, replacing
$L-1$ by $\lambda(L-1)$ above. Allow either relative sign and
$0\le\lambda\le2$. The three $q=4$ cases all have two leaves, $L=2$.
They give 377,361 returns in 1,572,864 trials. For this separate pooled
comparison a .0016 allowance spends at most .0009 sampling failure,
again with .0001 for pair calibration. The interval test covers
every .001-wide cell including both endpoints, carrying the two
calibration errors through the complex amplitudes. It excludes the
negative sign throughout and restricts the positive sign to
$[.904,1.061]$. The registered value 1 survives. This is an outer bound
in the specified family. The comparisons share samples. The statistical
allowances describe repeated simulated draws, with no allowance for
model error. A physical second remains uncalibrated.

## One early bit can be detected arbitrarily late

Change the control. Copy the **first active contact's** home answer,
even if other contacts remain in list one. For the registered prices
$g=\pi/4$, $\chi=1/108$ and all three contrasts, interval arithmetic
gives $.499\le |b|^2\le.501$. The two branches remain orthogonal under
the same subsequent free evolution. Their normalized probabilities at
the rank-one home detector sum to at most one by Bessel's inequality
within each marker sector. The copied return is therefore at most
.501 at every positive list end. This holds after mixing hidden colours.

On a tree with $D\ge2$ positions the free list is a fixed unitary.
Resolve the initial home into its orthogonal eigenprojections and
remove a common phase. Its return is

$$
\left|w+\sum_{i=1}^{D-1}a_i e^{2\pi i n t_i}\right|^2
$$

with nonnegative squared weights summing to one and relative frequencies
$t_i$ in turns per list. For any positive starting list $K$, place the
phases at multiples $jK$, $0\le j\le10^{D-1}$, in boxes of side
one tenth turn. Two occupy one box. At their difference
$K\le n\le10^{D-1}K$ all relative cosines are at least
$\cos(\pi/5)>.809$. The free return is at least .654481 and exceeds
the copied return by over .153. Finer boxes on the combined frequency
list also give simultaneous approximate returns of any finite family,
as used in the [split test](../row_13/SPLIT_TAGS.md).
See also [finite quantum recurrence](https://arxiv.org/abs/2604.14995).

[Lean](TreeReturn.lean) checks the ten-bin implication, the copied
bound given the projection inequality, and the observable contrast
given the spectral and control bounds. The field reduction, spectral
representation and detector argument above supply its hypotheses.
The [192-bit checks](test_tree_return.py) independently propagate
both branches. On every sampled path a free return above .654481
occurs within 15 lists of each start 1, 103 and 257. A separate
search found a common stop at list 22 with contrast above .1719 on
all twelve paths. At 1512738930 the rates there are .978817 and
.492662. These later figures are calculated probabilities.

The proof concerns recurring coherence on a fixed finite release.
It leaves permanent localization, binding, moving exteriors and
three-dimensional free motion open. The [352-pair result](PAIR_WINDOW.md)
has a different, uniform two-visit guarantee.

## Reproduce from the repository root

```sh
o=model/candidate_laws/reciprocal_seam_v5/openwave/row_04
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v5.openwave.row_04.tree_return
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true "$o/test_tree_return.py"
(cd Lean && lake env lean -DwarningAsError=true "../$o/TreeReturn.lean")
```
