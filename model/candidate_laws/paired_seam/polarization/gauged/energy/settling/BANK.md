# Can the neighbours weigh a change they cannot identify?

Yes, within a specified family of changes. Start from the
[settled word](README.md) with one occupied parity at each spin
of each component. Home A reverses an unknown subset of its ten
parities without changing the counter or the electric word.
A repeats its choice on fresh preparations. No clock or detector
result from A goes to the [reader](neighbours.py).

The other three homes can recover the change of mean energy in
units set by receiver 0. They can do so even if the comparison
forgets which spin changed. Keeping both spin readings separately
also distinguishes the 1024 choices at the stated precision.
These conclusions refer to the preparation work on the whole
word. They do not identify a propagating particle or a rest energy.

## One clock fails in both directions

Use the [local phase](CLOCKS.md) at 0 on the first spin of the
neutral component. Number the ten modes from 0, with the two
spins of each component consecutive. Write $t_x$ for the
duration of one reproducible tick at $x$. The inferred quantity
is $t_0\Delta\mathcal E$ with $\hbar=1$.

* Compare reversal of 6 with reversal of 8. The two have the
  same mixing and spin. They cost exactly the same. Only 8 has
  an exchange correction with the chosen clock.
* Compare reversals of 0, 1 and 2 together with reversals of
  6 and 7 together. Neither preparation uses the neutral
  component. The clock reads the same since $3\cdot4=2\cdot6$.
  There is one more exchange cost in the first preparation.

On Level 1 at $\lambda=1/256$ the first pair differs by
$1.9922\times10^{-5}$ rad per tick at the clock. The second
pair differs by $7.4120\times10^{-5}$ in the work comparison.
These are differences of calculated means. Both exceed their
respective uncertainty budgets for the full reading below.
A scalar calibration of this one clock would miss one or the
other effect. The result concerns this clock and this family
of sources. It makes no exclusion about a metric measured by
independent instruments.

## Recovering the preparation work

Use A's neighbours in the order $0,C,B$. At Level 1 these are
0, 12 and 19 for source 16. At every level A is the first
neighbour of 0, C is next after 0 around A and B is the
remaining neighbour. Use each of the ten modes as a probe.
On each receiver keep its own tick stable across all settings.

Write $M_i=|q|g_i$, $S=\sum_i M_i$ and $R=2\sum_{j\in F} M_j$
for reversal set $F$. For a source spin $s$ let $V$ be the sum
of $|T_{As,xt}|^2$ over all three neighbours and both target
spins. On each edge the two diagonal Wilson entries have equal
modulus. The two off-diagonal entries also have equal modulus
by conjugation up to sign and link phase in the [transport
rule](../../../../../reciprocal_seam_v6/geometry.py).
Thus the squared moduli have equal spin row and column sums,
independent of the component. In particular $V$ is the same
for both source spins.

Only the trace at A changes, from $-S$ to $-S+R$. Its three
incident edges each carry one third of the cross term. Its
on-site sum of squares is unchanged. The exchange cost is
additive because the other homes stay filled in their original
orientations. The [word expectation](words.py) therefore gives

$$
 \Delta\mathcal E=R(1+2\lambda S)-\lambda R^2/2+C_F,
 \qquad C_F=\frac{2\lambda}3 V |F|.
$$

Let $d_{xi}$ be the ordinary phase minus the phase with the
source changed, per tick at $x$. By the [mixed difference](CLOCKS.md)
these ten readings sum the contributions of the individual
reversals. Write $W^x_{ij}$ for the squared hop from $j$ at A
to $i$ at $x$, zero for different components. Then

$$
 d_{xi}=\frac{4\lambda t_x}{3}
  \sum_{j\in F}(M_iM_j+W^x_{ij}),\qquad
 Z=\sum_{xi}\frac{t_0}{t_x}d_{xi}
   =2\lambda t_0 S R+2t_0 C_F .
$$

Read $B_{xi}=2t_x M_i$ by reversing the surroundings of the
probe on a separate exposure. Set $S_0=\sum_i B_{0i}/2$.
The ratio $B_{00}/B_{x0}$ supplies $t_0/t_x$. A known reversal
of mode 0 at A gives the reference vector $d^*_i$ at receiver
0. Since the probe 2 is on another component,
$c=3d^*_2/(B_{02} B_{00})=\lambda/t_0$. With $R_0=t_0 R$,
eliminating the exchange cost now gives

$$
 \boxed{t_0\Delta\mathcal E
   = R_0 + c R_0(S_0-R_0/2)+Z/2 .}
$$

There are two ways to obtain $R_0$.

### A single source standard

At 0 form $P(d)=\sum_i B_{0i} d_{0i}$. For every column $j$,
$\sum_i M_i W^0_{ij}=M_j V_0$, where $V_0$ is the single
edge spin sum. Thus the projection of each column is
proportional to $M_j$, with the same factor containing
$\sum_i M_i^2+V_0$. This gives

$$
 R_0=B_{00} P(d)/P(d^*).
$$

All the sums can use just the pair averages of the fitted
phases, duplicating that average for the two spin entries.
The distinct-component reference and bare readings work with
the same averaging. The reader needs no value of $V_0$ and
no list of candidate reversals. Exchanging the source spins
within a component can give identical averaged records. In
particular settings 1 and 2 as binary masks are tied.

### Resolve the settings as well

Record the responses of all receivers to each of the ten single
reversals. For each possible subset add its columns and compare
the resulting 30 entries to the test response. If exactly one
candidate survives, use $R_0=\sum_{j\in F} B_{0j}$. With a tie
keep all surviving settings. With no candidate reject the record.

Let $e$ bound each absolute phase error. For a subset of size
$k$ the ordinary baseline occurs $k-1$ times in the residual.
The $k$ single settings and the test occur once each. The
absolute error is at most $2\max(1,k)e$ per entry. Hence if
the smallest maximum-norm separation of two ideal sums exceeds
$40e$ plus arithmetic allowance, even the worst allowed errors
cannot admit a different choice. The [comparison](bank.py)
also checks every ideal sum against a separate evaluation of
the changed occupations. It doubles the reading radius around
the ideal data for enclosing all the reported work intervals.

## What precision would be needed?

Use the [same two instruments](CLOCKS.md) as for the local
clock. The diagonal ticks at $0,C,B$ are 0.011, 0.0095 and
0.0125. The smallest separation across the four levels and
both positive couplings is $4.86\times10^{-7}$, above the
required $2.70\times10^{-7}$. The largest absolute deviation
of a reported work endpoint from the calculated work is below
$2.2\times10^{-6}$ with classification and $2.3\times10^{-4}$
with the single standard.

For one unknown repeated preparation the full method takes
390 settings, the single standard 100. At 48 signed means per
setting and risk 0.01 each design separately needs 75679 or
68874 independent repetitions per mean by the stated bound.
A joint experimental claim across many unknowns would require
a shared risk budget. The enumeration here checks predictions
for each possible unknown. It supplies no experimental counts.

For the unfiltered generator the report rescales the longest
tick to $0.008/(1600n)$ and uses the initial-slope uncertainty
instead. All four levels still separate the settings under
that bound. Its count requirement is prohibitive.
The electric and global versions give the same cost comparisons.
At zero coupling all 1024 settings are tied and the reference
projection vanishes. The [checks](test_neighbours.py) also use
opposite background sign, changed ticks, biased quadratures,
coarser precision and altered readings. They compare the local
calculations with direct differences of complete word energies.
