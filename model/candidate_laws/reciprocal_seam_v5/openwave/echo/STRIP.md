# A reversible code with the seven path distances

**2b · Shared records.** The [seven first-receipt observers](../../research/holography/receivers/README.md)
can encode their matched version numbers in three signed coordinates on the
default integral chart. On **a different seven-site comparison** the same
coordinates reproduce all 21 shortest path lengths. This is a compatibility
test. Its inverse uses integer precision. A physical ruler requires a separate
[return comparison](RETURN_PLAN.md).

## The route test

Use the [central lifts](../../research/holography/receivers/central.json).
For $s=(1,0,1,1/9)$ project to $y_0=y_1$ by $y=x-(x_0-x_1)s$, then take

$$
z=\tfrac12(y_0-y_2,\ y_2+y_3,\ y_0-y_3).
$$

| Station | Name | $z$ |
|---|---:|---|
| C (observer 0) | 1597151118 | $(0,0,0)$ |
| A₁ | 1597151119 | $(1,0,0)$ |
| F+ | 1597151117 | $(1,1,0)$ |
| T | 1597151114 | $(1,1,1)$ |
| F− | 1597151115 | $(0,1,1)$ |
| A₂ | 1597151113 | $(0,0,1)$ |
| A₀ | 1597151106 | $(0,-1/9,-8/9)$ |

On the first six, $\|\Delta z\|_1$ gives the shorter arc length around
the cycle. From A₀ it gives 1, 2, 3, 4, 3, 2 in table order. These are the
predictions if a sender's first joint mirror-and-return delay, counted from
the first completed sender contact in units of its own contact period, reads
one unit per link on an isolated shortest path. The [test](test_strip.py)
checks the distances against the induced [registered contacts](../../cloud/receipts/level202-r13952/catalogue/central.json).
It measures no delays. A joint hit requires comparison with the mirror's
report. A change visible at the sender alone can cancel.

The six lifts already lie on the projection plane. For any projection along
$s$ with $s_0\ne s_1$, A₀ starts at $(1,-1,1,1)$ and
$|\sum z_i|=|(s_0+s_1)/(s_0-s_1)|$. If $s_0,s_1>0$ this exceeds one.
Thus a strictly positive direction cannot give the leaf length here.
Equal first components give a parallel direction. This restriction concerns
only this family of projections.

## Why the counts survive

The [default lift](../../research/holography/receivers/glue.py) of all
152,773,440 shared origins satisfies $-5\le d=x_2-x_3\le2$.
In [case 2](../../research/holography/receivers/glue.json), the last two
entries differ by twice a difference of binary flags or coincide, with
gap $-2$ at B⁻. The six other cases are exhausted by the
[near-B extract](../../research/holography/receivers/four.json).
Classifying by the two first supplier slots gives gaps $-5,-4,-3,0,0,2$
and saturates the archive totals for cases 0, 1 and 3.

Equal coordinates would require two integer lifts to differ by
$m(9,0,9,1)$ for integer $m$. Their gaps would differ by $8m$, forcing
$m=0$. Explicitly, for $(i,j,k)=18z$ take the unique $d$ in the strip
congruent to $k-i$ modulo 8. Then

$$
x_1=(i+j+k)/18,\quad x_0=x_1+(9d+i-k)/8,\quad
x_2=x_0-i/9,\quad x_3=x_2-d.
$$

Each observer can add its known projected anchor to its relative readings
before decoding. The seven versions are the maximum absolute differences
from the seven original four-coordinate anchors C, A₀, A₁, A₂, B, B⁻, B⁺.
Labels still identify the origins. This uses the archived lift and counts,
without assuming that three-dimensional distances equal the versions.

**Controls.** Absolute error below $1/36$ in each restored coordinate
suffices by rounding $18z$. On the whole strip the midpoint of the codes
for zero and $(1,0,1,0)$ is ambiguous at equality. Widening the gap by
one admits a collision between $(0,0,0,5)$ and $(9,0,9,6)$.
These are arithmetic controls. An actual archive control uses direction
$(1,0,1,1)$, which gives the same 21 lengths but maps both C and
1597151107 to zero. A₀ has count 1 for both. C has 0 and 2. Retaining
A₀'s count would fail to distinguish those reports.

[Run the standard-library check](strip.py) from this directory with
`python3 -B strip.py`. It checks the [manifest](../../cloud/receipts/level202-r13952/manifest.json)
SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`
and the common join identifier on the three extracts. The full join
counts come from their existing replay.
