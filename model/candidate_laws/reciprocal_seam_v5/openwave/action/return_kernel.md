# Can one observer read the price three contacts away?

**2a · Return experiment.** Observer 0 asks only “is the lower charge
here?” Six frequencies measured through the third visit recover the hop
probability on each of three successive links. Three more frequencies
with intermediate questions predict the uninterrupted fourth and eighth
returns. No shared phase reference is used.

**2b · Range.** The [independent echo survey](../echo/README.md#3-minimum-delays-and-the-integer-chart)
places the three receivers at one, two and three sender visits on each
route. At equal electric settings the measured transmissions agree at
all three ranges. A large change of return frequency survives at *fixed*
transmission. It comes from the phases of the unobserved motion.

[Calculation](return_kernel.py) · [Detector probabilities](return_kernel.json) ·
[Independent blocks and error checks](test_return_kernel.py)

## The observer comparison

Add 1597150000 to the names below. C = 1118 is observer 0. The routes
to T = 1114 pass through 1119,1117 (A₁) or 1113,1115 (A₂). The
[registration](../echo/compare.py) checks the enrolled contacts and
the [shared origins](../world/frames.py) on Level 202,
job 20261216-v5-r13952-02, seed 2026120202, shot 0, manifest SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.

Use fresh simulated follow-ups on each isolated path. Put label 5 at C
among three singles 1. Set initial fields in thirds along C to T to
$(6,6,E)$. Hold the exterior fixed within each launch. The primary
records all singles and leaves the charge order unchanged. In one
[release list](../../SPEC.md#release-and-detection) the successive
links on A₁ fire in order 1,2,3. On A₂ link 2 fires first, then 1
and 3 together. C has one visit per list. It can read at that visit
since subsequent operations elsewhere preserve its charge and commute
with this question. The appointments, preparations, work and optional
sharp local questions are supplied. A miss keeps all away alternatives
coherent. Resolving the position elsewhere would change the instrument.

Each entry counts a final home hit **and** misses at exactly the
specified earlier checks, divided by all attempts. Other visits are
unread. For the first six numbers $(x,y,z,t,u,v)$ the stop and set
of checks are
$(1,∅),(2,∅),(2,\{1\}),(3,∅),(3,\{1\}),(3,\{1,2\})$.
The last three use stop 4 and checks at 1, at 2, or at both.
The inverse sees these nine frequencies alone.

| Route | Initial E | Home at 2 | Inferred hops 1, 2, 3 | Held T arrival | Held home at 4, 8 |
|---|---:|---:|---|---:|---|
| A₁ | 6 | .701071 | .484912, .484912, .484912 | .114022 | .397969, .516012 |
| A₁ | −10 | .701071 | .484912, .484912, .484912 | .114022 | .725519, .604251 |
| A₁ | 14 | .701071 | .484912, .484912, .441798 | .103884 | .632006, .596804 |
| A₂ | 6 | .551431 | .484912, .484912, .484912 | .114022 | .737829, .494501 |
| A₂ | −10 | .551431 | .484912, .484912, .484912 | .114022 | .426256, .741334 |
| A₂ | 14 | .551431 | .484912, .484912, .441798 | .103884 | .635799, .401231 |

On silent copies
the unique earliest outward path predicts the three cumulative products
of the inferred hops. The listeners check after matched writes 1,2,3
on A₁ or 2,3,4 on A₂. The [zero-field ranging trials](../echo/survey.json)
use separate releases. Both routes attain the minimum visit distances.
Repeat the range check at the actual fields. On fresh copies one
listener now asks at first arrival and C reads a return. There is no
earlier change. The first change at C exceeds .053 in magnitude in all
18 trials at the same one, two and three extra visits from first send.
The joint hits must have probabilities
$p^2(1-q),(pq)^2(1-h),(pqh)^2$ respectively. Each path retraces its
outward hops and must stay once on the next link if there is one.
All arrival, joint and held home probabilities agree with predictions
within $2×10^{-11}$.

## Eliminate the unobserved homes

The [release action](README.md#action-fixed-by-the-registered-contacts)
fixes a one-list unitary $U$. In this single-tag tree each position
fixes the entire word and all internal fields. Write $e$ for the home
alternative, $P=ee^*$ and $Q=I-P$. Starting at home, eliminate the
three away amplitudes by iterating the $Q$ block. The resulting
retarded equation for $r_n=e^*U^ne$ has $r_0=1$ and

$$
 r_n=\sum_{j=1}^{n} K_j r_{n-j},\qquad K_j=e^*U(QU)^{j-1}e .
$$

This is the exact boundary kernel of the finite equations. Its first
three squared magnitudes are $x,z,v$. Keeping only the instantaneous
term predicts $y=x^2$, wrong by over .28 on both routes. The kernel
also predicts what a check changes, since a recorded miss inserts $Q$.

**Separate the links.** Let $D_k$ be the Gram determinant of
$e,Ue,\ldots,U^{k-1}e$. For hop probabilities $p,q,h$ in spatial order,

$$
 D_2=p,\qquad D_3=p^2 q,\qquad D_4=p^3q^2h .
$$

On A₁ use $U^*$, which conjugates the Gram entries. The contacts
now act far to near. On A₂ write $U=G_3G_1 B$ with $B$ the first
layer, including idle phases, and $G_i$ the two-site blocks of the
second. Conjugating by $G_3$ to give $G_1 B G_3$ fixes the home
vector. Again only one new site can be reached per list, and the
new amplitude is the product of forward hops up to unit phases.
The triangular column determinants give the formulas above.

Set the phase per list so $r_1=a=\sqrt{x}>0$, write $r_2=b,r_3=c$.
Then $z=|b-x|^2$, $u=|c-ab|^2$, $v=|c-2ab+a^3|^2$ by expanding
the misses. In the Gram matrix with entries $r_{j-i}$ use negative
indices for conjugates. Expanding the determinant gives

$$
p=1-x,\quad q=1-z/p^2,\qquad
D_4=p^3-z(2p+y)+xu-v+\frac{z(t-u)+y(v-u)}x .
$$

Thus $h=D_4/(p^3q^2)$ needs only those first six rates when $xpq>0$,
even when the phases are real.

**Predict later records.** Take $\Re b=(y+x^2-z)/(2x)$ and recover
$\Im b$ from $y$ up to conjugation. The three squared distances
$t,u,v$ to $0,ab,2ab-a^3$ recover $c$. The final three measured
squares are distances of $r_4$ to $ac,b^2,ac+b^2-xb$.
Differencing gives two linear equations each time. Both triangles
are nondegenerate here. For the four-column Gram matrix $G$ solve
$G\alpha=(r_4,r_3,r_2,r_1)^T$. Its positive determinant makes the
columns a basis of this four-dimensional sector. Applying $U^n$
to the expansion of $U^4e$ gives
$r_{n+4}=\sum_{j=0}^3\alpha_j r_{n+j}$ at every age.
This determines the kernel by subtraction and every finite home
yes/no history by inserting $P$ or $I-P$. A common phase per visit
and conjugation preserve all these probabilities. This exact implication
assumes the repeating unitary, dimension and stated instrument.

## Electric calibration and the limit for OW-23

Independently take $g,χ$ from the two [five-home rates](strict_price.json)
on their positive short branch. The crossed link changes by +4,
so the diagonal price difference is $(16+8E)χ$. A two-order block
predicts $g^2(\sin w/w)^2$, $w^2=g^2+[(8+4E)χ]^2$.
This fits all 18 inferred hops. Changing 6 to −10 reverses the price
difference and preserves its magnitude. All hops stay fixed while
the fourth home rate moves by over .31. Setting 14 doubles the
difference, and the inferred third transmission falls by over .043.
With the last field hidden, that control is exactly equivalent on
these charge histories to doubling its local $χ$ at field 6. The two
generators differ only by an additive scalar. This single-deficit protocol needs
an independent initial-field reading to separate them. The
[matched stock comparison](hidden_price.md) resolves the ambiguity
without that reading.

The [interval check](test_return_kernel.py) allows $10^{-5}$ absolute
error per first-six probability. The inferred hops stay within .0036
of the receipt. On $0<w<π/2$ with positive price and transferable $g$
from two separate rates accurate to $10^{-7}$, all inferred $χ$ lie
between .0080 and .0105 radians per comparison per squared field
reading. For all nine input errors at most $10^{-6}$ the fourth
return forecast is within .004. At $10^{-8}$ the eighth is within
.022. These are separate sufficient budgets around the supplied
rates, with no claim of finite counts or uniform accuracy at all ages.

This tests a constant local price on links at distinct **receiver
ranges**. Every link still spans one contact. An intrinsic change with
probe resolution, an independent physical length and a charged onset
scale remain open. Neither delayed interference nor a changed boundary
field establishes running.

Run `python -B -m model.candidate_laws.reciprocal_seam_v5.openwave.action.return_kernel`
from the repository root. Run `python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v5/openwave/action/test_return_kernel.py`.
