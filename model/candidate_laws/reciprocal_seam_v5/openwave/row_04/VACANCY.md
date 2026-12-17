# One observer sees persistent neutral motion on a complete three-home line

**2a · OW-04.** A vacancy moves among two neutral singles. On every odd
visit the initially occupied left end reports empty with probability at
least **23/108**. Compare a second arm in which only that observer copies
its occupancy after each visit and discards the answer. In **every two
successive even stops**, however late, the empty frequencies differ by
more than **1/10** at one or both. Both arms conserve one vacancy, two
singles and every electric reading at every step.

[Archive extract](vacancy.json) · [Reader and predictions](vacancy.py) ·
[Checks](test_vacancy.py) · [Registered release](../../SPEC.md#release-and-detection)

## Which copies qualify?

Add 1,561,781,000 to the names. Use the [seven receiver views](../world/README.md)
of Level 202 job 20261216-v5-r13952-02, seed 2026120202, shot zero,
[manifest](../../cloud/receipts/level202-r13952/manifest.json) SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
The settled-centre survey suggested this retrospective example. The
extract checks 15 initial reports in all 28 reconstructions and adds
the separate sharp primary histories. Journal delivery alone omits the
final loads. The archived shot passed both exterior checks.

L (143) meets only C (142). C meets L, 148, then R (225). R meets
227 then C. Other gateways abstain. Ask **148 and 227** whether each
ended double. Retain both possible final placements within the line.
Dropping either check admits the same line labels and internal fields
with an additional eligible neighbour. With both doubles, these are
the only exits and every internal edge stays active.

Start fresh sharp trials from the same records with zero links.
Close the five local lists under all earlier offers. The 14 contacts
include two independent branches.

1. C and L begin as singles of label 4. For 148 to end double it must
   keep its double against C and then against single 151. Probability 1/4.
2. At 227 an initial single meets single 224, then vacant R, then 226.
   It must keep its single against R and receive a double from 226.
   A vacancy facing a double would split into singles. At 226 the
   initial double survives its earlier visit to 237 with probability
   3/8. Indeed 237 is single with probability 3/4 after meeting a vacancy
   then a single, and only then can the double stay, half the time.
   Thus 227 ends double with probability 3/32.

Hence the checks pass on **3/128** of starts. At the last C–R visit a
single meets a vacancy. A fresh private placement bit gives 440 and
404 in L,C,R order with equal probability, even if unread. The archive
has 440. These are repeat-trial predictions, with no conditioning on a
later detector answer.

## Can L check the neutral preparation?

On separate accepted copies ask only whether L's electric link changes
at its first continuing visit. Allow arbitrary sharp single labels at
L,C with charges $q,r$ in thirds. The checks above still give the same
equal placement weights. C now offers a vacancy or its initial single.
The [registered two-order action](../action/README.md) gives the rate

$$
  [p(q)+p(q-r)]/2,\quad p(0)=0,\quad
  p(j\ne0)=(g\sin w/w)^2,\quad g=\pi/4,\quad
  w^2=g^2+(j^2/216)^2 .
$$

The C–R field contributes a common phase on that visit. The rate is
zero exactly for two uppers and exceeds .24984 otherwise. Changing L
alone from 4 to 5 preserves every primary load and link change but
trips this check. This uses the fair placement law, the specified
release exposure and no further selection. For mixtures of these sharp
preparations an upper bound $e$ on the rate limits contamination to
$u\le e/.24984$. On matched mixtures the contrast below remains at
least $.1-1.1u$ at the selected stop, before frequency errors. Altering
the placement weights would void the calibration.

## Why the contrast lasts

**1 → 2a.** Every active visit preserves the label multiset by exchange.
With equal charges the internal fields stay zero. Repeat C–L then C–R,
the priority order at C. Each end counts one active visit per period,
C counts two. L can read its own result immediately after C–L since
the C–R operation leaves L untouched. Each stop uses fresh copies.
In vacancy order L,C,R the period matrix is

$$
 V=\tfrac12\begin{pmatrix}1-i&1+i&0\\1&-i&1+i\\i&1&1-i\end{pmatrix}.
$$

The initial vacancy excludes L and averages the other two columns. Thus
$P_n=(1-|V^n_{LL}|^2)/2$. Put $v=(\sqrt7-3i)/4=e^{-i\theta}$.
The eigenvalues are $1,v,-\bar v$. Their L weights are $1/3$ and
$(1\pm1/\sqrt7)/3$ respectively, from the uniform eigenvector and
$V_{LL}$. Expanding with $c=\cos(n\theta)$ gives

$$
 P_{\rm odd}=\frac{23}{108}+\frac43(c/\sqrt7-1/12)^2,\qquad
 P_{\rm even}=\frac{26-14c-12c^2}{63}.
$$

For $c'=\cos((n+2)\theta)$ we have $c^2+c'^2+cc'/4=63/64$.
At least one absolute cosine exceeds $5/8$. On that even stop
$P$ is either below $67/336$ or at least $4/9$. Thus its distance
from $1/3$ is at least $1/9$.

For the copied arm start with $M_0=\mathrm{diag}(0,1,1)/2$.
Each period apply $V M V^*$ then erase only entries between L and the
other two positions. This leaves coherence between C and R.
The squared Frobenius distance from $I/3$ cannot increase. After ten
periods it is exactly $156891967/1649267441664<.01^2$ by the integer
recurrence in the checks. Thus at the indicated stop the free and
copied rates differ by more than .1. For earlier even pairs the exact
rates at $n=0,2,4,6,8,10$ have denominator $4^n$ and numerators

| Arm | 0 | 2 | 4 | 6 | 8 | 10 |
|---|---:|---:|---:|---:|---:|---:|
| Free | 0 | 7 | 115 | 1251 | 4675 | 500707 |
| Copied at L | 0 | 5 | 85 | 1341 | 21797 | 347725 |

With perfect preparation, absolute errors below .05 per conditional
frequency preserve at least one contrast. Scoring every failed check
as zero instead gives a gap over 3/1280 per original start.

**2b · Limits.** The same addressed records determine the eligible
line in every view. The archive shows an acquired sibling appointment
at C with L (slot 1). That [booking](../../SPEC.md#appointment-and-custody)
belongs to a separate comparison. The fresh experiment branches after
the primary and omits the booking. It supplies a release start, fixed
exterior, adequate work, the repeated matched clock and access to
terminal readings. The theorem holds for every finite horizon on that
schedule. It distinguishes coherent motion from frozen occupancy and
the specified recording control. Confinement here uses the two doubles.
It establishes neither self-binding in a larger medium nor a lifetime
in proper seconds.

From RER with the project dependencies run

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_04
python -B -m "$p.vacancy"
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_vacancy"
~~~

The optional `extract()` reads only indexed rows from the mounted
material and seven-way join, verifying the manifest without rehashing
the full arrays.
