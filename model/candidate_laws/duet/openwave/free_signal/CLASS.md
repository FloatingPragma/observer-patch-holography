# Which opening can the twelve late face reports identify?

**The four writer and probe orientations can be read back without
being told which homes began with either sign.** Supply the L0 contact
calibration, blank starting edges and at most two opposite pairs.
At a common cut with every load single give the reader only the
twelve signed pentagon sums in Duet's native orientations. It can
identify the vacancies and doubles in all four cases. No early detector
hit, path label, reserve reading or elapsed time is needed.

[Checker](class_read.py) · [Counts and native examples](class_read.json)

## Results across all opening locations

| Pairs | Unique openings | Openings with a partner |
|---|---:|---:|
| 0 | 1 | 0 |
| 1 | 380 | 0 |
| 2 | 28,710 | 360 |

An opening here specifies the two signed sets of homes. Every opening
in the last column has a distinct second opening which can actually
reach **the same twelve final numbers**. There are 180 such classes.
A particular record may still rule one member out. Uniqueness in the
middle column applies to any all-single cut, whenever reached. These
counts do not assume that every initial budget permits settlement.

All 180 pairs also admit [matching prices and local clocks](PASSIVE.md).
When earlier records and individual edges are withheld, a new experiment
with [an extra probe prepared at opening](ACTIVE.md) distinguishes them
through the first local movement probability.

For the positive examples, take signs $s,-s,t,-t$ at 0,10,15,6.
The receipt replays four positive words with the five writer contacts,
immediate probe cancellation and then face 9, also 5 when $s=t$.
Each checks a unique answer against every location in the table.
The criterion is independent of that selected word.

A late observer may reconstruct the sums from the last changes on
the delivered cut, using initial zeros where needed. Alternatively
the twelve sums can be refreshed on their own face questions if
the lottery continues after the edges stabilize. They cannot be
assembled from unrelated face readings during evolution without
checking the common cut. The checker reconstructs the reported
edges to form the sums, then passes only those sums to the reader.
The additional event histories would usually make the inverse
problem much easier.

## Integer calibration

Use the 20 by 30 home incidence $D$, the 30 by 12 native face
columns $C$, and $L=DD^\mathsf T$. At an all-single cut the
conservation law gives $De=q=1-a_{\rm opening}$. The vacancy is
positive in $q$. The input is $f=C^\mathsf T e$. A face payment
changes $f$ by a column of $C^\mathsf T C$ up to sign.

Let $G_{ij}$ be the entries $(0,-19,-27,-32,-34,-35)$ at the six
contact distances 0 through 5. The checker verifies
$GL=60I-3\mathbf1\mathbf1^\mathsf T$. Subtract row 0 from each row
to get $H$. Thus on neutral integer vectors

$$
Hq\equiv Hq'\pmod{60}\quad\Longleftrightarrow\quad q-q'=Lz
\quad\text{for some integer }z .
$$

For the forward direction use $z=H(q-q')/60$ and symmetry of $G$.
The reverse follows from the displayed calibration. The checker
solves along a tree of neighbouring faces for $W$ with
$WC^\mathsf T\equiv HD\pmod{60}$ and verifies all 30 columns.
The observer reads $Wf\bmod60$ and looks up the corresponding
opening set. Normalizing at home 0 fixes an additive constant and
conveys no information about the source.

Equivalently this computes the class of $f$ modulo integer columns
of $C^\mathsf T C$. Indeed if $q-q'=Lz$, then $e-e'-D^\mathsf Tz$
is an integral circulation. It is an integer sum of signed face
boundaries by splitting into simple cycles and summing the enclosed
faces on the sphere. Conversely if $f-f'=C^\mathsf T Cb$ then
$e-e'-Cb$ integrates to an integer home potential because its sums
on all facial cycles vanish. Hence $q-q'$ is in the image of $L$.

## Why exactly these ambiguities occur

Write $q-q'=Lz\ne0$. Each entry has absolute value at most two and
the sum of positive entries is at most four. Summing over the maximum
set of $z$ bounds the size of its edge cut by four since every crossing
drops by a positive integer. The checker tests all edge subsets of
sizes one through four for even intersection with every face.
The only possibilities are the 20 single-home boundaries and the
30 boundaries of adjacent pairs. A singleton on either side forces
absolute charge difference at least three. A pair has four crossings,
so each must drop by exactly one. If the range of $z$ were at least
two, both the maximum and minimum sets would be adjacent pairs.
Indeed the same argument applies at the minimum, and an extremal
set of size 18 would force its two neighbours outside that set to
be at the next level. Each extremal pair uses all four units of
its sign, so every intermediate home has $Lz=0$. An outer neighbour
of the maximum pair must then touch a lower level. But the cut
of the top two levels also has size at most four and contains at
least six homes on its upper side. Hence its lower side consists
only of the minimum pair. The two pairs must have the same four
outer neighbours, which the checker excludes on L0.

Thus up to a constant $z$ is the indicator of an adjacent pair or
its negative. On the two homes $q$ has two vacancies and $q'$ two
doubles, after interchanging openings if needed. At the four outer
neighbours split two doubles for $q$ and two vacancies for $q'$.
There are $30\binom42=180$ choices. The outer neighbours cannot be
adjacent to each other, by the absence of triangles and quadrangles.
No opening has a third partner. The direct enumeration checks the
classification independently.

## Native witnesses from the reserve floor

All hands start at tag 4 and every price starts at three. If the two
chosen outer neighbours touch different members of the central pair,
use two disjoint strict comparisons in each opening. If both touch
the same member $x$, call the neighbours $a,b$ and the other member
$y$. Cancel on $x$–$a$, send the released half from $a$ via $x$ to
$b$, move the live sign from $b$ to $x$, and cancel on $x$–$y$.
For the second opening interchange $x,y$ and use the other two
neighbours. In both constructions the final fields differ by exactly
the gradient of the pair indicator. All faces are stable.

For example take vacancies 1,2 with doubles 0,5 versus vacancies 3,9
with doubles 1,2. Both five-contact words leave sums −2 on faces
0 and 1 and zero elsewhere. Every price also agrees, with the only
two spare halves at 1 and 2. The native instrument checks both
members of all 180 classes with strictly positive probability.
These are selected histories. No equality of their frequencies or
of all earlier readings is claimed.
