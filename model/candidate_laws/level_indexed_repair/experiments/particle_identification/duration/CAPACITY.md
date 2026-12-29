# How many readings can a local clock record?

On the complete Level 202 sphere with four units per
working register, the ordinary opening forces **3,205 to
3,456 receipts at observer 0**. At home 138, lane zero,
it forces **683 to 744**. This holds for every choice of
initial directions. The corresponding ranges on the
supplied bounded simulation are disjoint from these.

This is [level-indexed repair v0.1](../../../SPEC.md).
The final law remains open. The complete-sphere result
is a finite implication. We ran the bounded opening and
the complete smaller spheres. We did not simulate the
complete Level 202 sphere.

[Predictions](CAPACITY_PLAN.md) · [Block check](capacity.py) ·
[Two local bounds](forecast.py) · [Native runs](ordinary.py) ·
[Observer books](ordinary.json.gz) ·
[One collector at the same spendable stock](ONE.md)

## 2a · Measured receipt counts

Each observer counts incoming payments from opening
through settlement. Give every working register four
units, placement one and no further grants. Use the same
two seeds, 87491 and 87492, everywhere. The two pairs in
each row give the counts at homes 0 and 138 in that order.
Both observers use lane zero.

| Domain | Seed 87491 | Seed 87492 |
| --- | ---: | ---: |
| Complete Level 2 | 2501, 969 | 2504, 969 |
| Complete Level 3 | 1653, 777 | 1653, 779 |
| Complete Level 4 | 3435, 774 | 3432, 774 |
| Complete Level 5 | 2655, 738 | 2650, 740 |
| Bounded Level 202, compact indices | 1914, 1275 | 1914, 1277 |
| Bounded Level 202, physical names | 2695, 480 | 2691, 480 |

All counts fall in the [registered intervals](CAPACITY_PLAN.md).
Each pair recurs with the opposite receipt priority. Reversing
independent work gives the same books and digest at each
priority. These repeats test the implementation.

### Why the patch differs

The [ordinary patch](../../../opening.py) selects collectors
at array positions congruent to 139 modulo 257. The
[whole sphere](../energy/recoil/sphere.py) uses the same
residue of the physical triangle name. For example, home
139 touches home 138. Its array position is 1077. On the
ordinary patch it can pay. By physical name it collects.

The two patch rosters select 13 and 12 internal collecting homes
respectively and have no home in common. Switching the
roster keeps the 3,226 names, outer absorbing edge, opening
directions, order rule and source labels. Each working
register gets four units, so the change in membership
also changes total funding. On this control the ratio of
the two counts goes from below two to above five. Both
inequalities hold for arbitrary initial directions by the
same interval test.

There is a separate effect of the outer edge. Even using
physical names inside the patch, home 0 receives at most
2,809 payments. Its complete-sphere lower bound is 3,205.
Using the bounded patch to estimate a lifetime count needs
an error allowance for both changes.

## 2b · Comparisons

Registers 0 and 276 on the whole spheres correspond to
registers 0 and 2010 on the patch. Each reader asks all
its working payers for the issues through their common
contact, in order. Match by direction and ordinal and
check the payloads. The two disjoint groups recover every
count in the table this way. The count resolution is one
payment. The ranges cover possible initial directions,
without a probability law for those directions.

A count ratio compares the lengths of two receipt lists.
The observers have no shared pair of start and stop
events in this test. In particular a ratio above four
on the complete sphere gives no rate of time dilation.

## 1 · A limit independent of sphere size

Let $N_u$ count all issues at working register $u$. Put
$e_u$ equal to its initial holding less one, between zero
and three. Use $N=0$ at collectors. Each door at $v$
pays at most $(N_v+2)/3$ times because the doors cycle.
At settlement each worker holds one unit. Subtracting
$e_u$ from $N_u$ gives the receipt count. It follows that

$$
(LN)_u=3N_u-\sum_{v\sim u}N_v\le 3e_u+6\le 15.
$$

Here $L$ acts on the three contacts, putting zero at a
collector. If a nonnegative function $w$ on homes is zero
on collectors and $Lw\ge1$ on workers, copy it onto both
lanes. Then $N\le15w$. A positive maximum of $N-15w$
would have to extend to all three neighbours and hence
along a path to a collector. This comparison uses the
actual cyclic rule even when many payments meet.

### A finite check for every level from six upwards

Group the descendants of each home six subdivisions back.
The 4,096 addresses in a block are consecutive. The
possible local collectors are one of 257 progressions,
with step 257. First assume none is exempt. For the
second case allow one exemption per block.

On each of the three sides number its 64 segments from
either end, taking the smaller index, from 0 to 31.
Two blocks meeting at an edge give each common segment
the same index. Give each index a proposed ceiling $b$
for the value at the boundary home. A corner home must
respect both contacts. For every block the verifier
requires

$$
0\le w\le C,\quad w_{\rm collector}=0,\quad
w_{\rm boundary}\le b,\qquad
3w_u-\sum_{v\,\mathrm{inside}} w_v
   -\sum_{\mathrm{outside\ sides}} b\ge1
$$

at each worker for the last inequality. Using the
neighbouring block's actual value can only increase
the left side. These local checks therefore give a
single valid comparison on the entire sphere.

| Allowed exemptions | Blocks checked | C | At most this many issues per register |
| --- | ---: | ---: | ---: |
| None | 257 | 1510 | 22650 |
| One per block | 4096 single removals, plus the first row | 2310 | 34650 |

The [checker](capacity.py) obtains trial values by a
linear solve. It multiplies by $10^8$, rounds and tests
each inequality on integers, counting both sides that
leave a corner. Only these checks accept the bound.
The graph uses the [three integer coordinates](intervals.py).
The tests also compare it with the native subdivision of
all twenty faces.

At Level 202 the seven protected names in the specified
placement have residues 0, 0, 3, 60, 61, 188 and 197.
No collector is protected. With arbitrary placements
of the five sources in distinct original faces and
readers at 0 and 3, at most one collector per block
can be protected.

### Even seven exemptions together

Allow any seven exemptions on the sphere. Start with
the first row above. At a restored worker the deficit
in $Lw\ge1$ is at most $1+3C$. On the graph of homes
with the remaining collectors fixed at zero, solve
$Lg_t=\delta_t$ for each restored home $t$. The
Dirichlet matrix is positive definite since every
worker has a path to a collector. The maximum principle
gives $0\le g_t\le g_t(t)$. The sum of squared edge
differences of $g_t$ equals $g_t(t)$, counting each
undirected edge once. Sum the differences along a
[path of at most 94 contacts](README.md) from $t$
to a remaining collector. Cauchy–Schwarz gives
$g_t(t)^2\le94g_t(t)$. Adding $(1+3C)\sum_t g_t$
to $w$ therefore suffices. The resulting limit on
issues and on receipts is

$$
15\,[1510+7(1+3\cdot1510)94]=44{,}743{,}620.
$$

### What a collective clock could change

For a fixed group of $k$ registers at the specified
Level 202 placement, even pooling every receipt gives
at most $22{,}650k$ distinct receipt entries. A clock
that requires a fresh receipt for every resolved step
needs at least $\lceil m/22{,}650\rceil$ such registers
to witness $m$ steps in one opening. Requiring several
witnesses per step can raise that cost. The argument
allows arbitrary motion, splitting and recombination
of the underlying payments.

The limit concerns the chosen registers. An excitation
can move on to others. A growing group, further grants,
or a measurement that infers duration between records
needs its own analysis. The result gives no time unit
or constraint on a particle mass.

## How the two narrow intervals follow

Take the working contacts within 192 steps of the reader
$x$, keeping both lanes distinct. This gives 91,302
registers around 0 and 81,285 around 276. For the six
executable domains use the whole working component.
In each case let $L_D$ use zero outside this region $D$.

Count each payment from $u$ on side $i$ in $c_{ui}$.
The three residuals $3c_{ui}-N_u$ are zero or a
permutation of $(2,-1,-1)$ or its negative. For any
nonnegative weights $p$ on $D$, put zero at all other
sites. The three neighbouring weights $z_i$ at $u$ give
the local error bound

$$
d_u=\max_i |3z_i-\sum_j z_j|.
$$

Indeed the weighted residual is zero or one of these
signed differences. Write $a_u$ for the number of
contacts from $u$ to workers outside $D$. Each outside
worker can pay on any one door at most
$J=\lceil22{,}650/3\rceil$ times. True collectors pay
nothing. Summing the balance on the inside with four
units at opening gives

$$
9\sum_D p_u-\sum_D d_u
\le N^\mathsf{T} L_D p
\le 9\sum_D p_u+\sum_D d_u+3J\sum_D a_up_u.
$$

The inside edges enter once in each direction and the
two ends of a working contact agree on its tickets.
The exterior term vanishes on a complete component.

Use two integer weight lists. With $S=10^{12}$ check
$L_Dp_-\le S\delta_x$ and $L_Dp_+\ge S\delta_x$
entry by entry. Nonnegative issue counts let us bound
$S N_x$ below by the left expression at $p_-$ and
above by the right expression at $p_+$. Round inwards
to integers and subtract three to get receipts.
[The calculation](forecast.py) proposes the two lists
by solving for a point source and adding or subtracting
a small multiple of the solution for a uniform source.
The final checks and sums use integers.

## A dip that repeats every eight levels

At observer 0 the count **must fall from Level 198 to
199 and rise from 199 to 200**, for every choice of
initial directions. At fixed Level 202, changing the
collector addresses alone forces the same ordering
of counts. The following intervals are predictions
for complete spheres, using placement one with the
same five source fractions as the Level 202 construction.
They cover every level from 7 to 202.

| Level modulo 8 | Example | Home 0 | Home 138 |
| ---: | ---: | ---: | ---: |
| 0 | 200 | 3325–3585 | 785–853 |
| 1 | 201 | 3223–3478 | 778–846 |
| 2 | 202 | 3205–3456 | 683–744 |
| 3 | 195 | 2016–2188 | 713–775 |
| 4 | 196 | 3099–3348 | 683–746 |
| 5 | 197 | 2532–2752 | 698–762 |
| 6 | 198 | 2589–2811 | 667–730 |
| 7 | 199 | 1854–2018 | 695–758 |

### Which part repeats?

A home on original face $f$ at level $l$ has number
$f4^l+j$. Only its residue modulo 257 enters the
collector rule. Since $4^4\equiv-1$ and $4^8\equiv1$,
the contribution from the face repeats after eight
levels. The [calculation](levels.py) checks that the
seven protected names remove no collector at any
of these levels.

The five original faces incident at corner zero all
list it first. Taking child zero repeatedly gives a
smaller triangle at that corner in each face. Across
the five triangles the joins are the same, since
subdivision uses the same midpoint on each
shared side. Use the last
seven subdivisions inside each triangle. Every home
there has the same local number $j$ at all the levels
considered. Its earlier subdivision digits are zeros.

The calculation checks every required contact in
the two regions, including the neighbours just
outside the 192-step cut. None crosses the side
opposite the original corner. Thus these contact
tables and their exterior contact counts transfer to
each larger level in the same residue class. As a
separate check, at Level 202 the physical address
recursion gives the same contacts. The unknown
outside payments are bounded afresh in each case.

For the control, keep the full Level 202 graph.
Within each face use the collector test
$(af+j)\bmod257=139$ for each of the eight
values $a=4^r\bmod257$. No protected site interferes.
Every six-subdivision block retains one progression of
collectors, so the same issue limit applies outside.
The two regions consequently give the row for $r$.
This changes which homes collect, including the amount
and location of funding implied by the working set.

The intervals repeat. Individual books need not repeat.
The comparison follows two fixed addresses. It gives
no identification of equal physical lengths, durations
or preparations of a species across different levels.

## Replay

From this directory with the model dependencies installed,
run `python capacity.py`, `python forecast.py` and
`python levels.py` for the bounds. Run
`python ordinary.py --read` for the saved
books and `python ordinary.py` in the native environment
to settle the openings and compare the uncompressed
records byte for byte. Their SHA-256 is
`e5dfd7da1147c7e46a3fe5957069df30173ad0fb0e94779bd25e41a1b8e87e9f`.
