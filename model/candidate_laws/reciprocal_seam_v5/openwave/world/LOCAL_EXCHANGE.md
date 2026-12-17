# Two neighbouring observers can predict an entropy change

**2a · A local comparison.** Ask whether a pair receives two singles at
its primary appointment. On the specified preparation, a one percentage
point increase in the frequency of that answer raises the entropy of
its three possible reports by about **0.00405 nats** to first order.
A second pair, with a different charge transfer, gives the same slope.
A receiver who combines the two reports gets a different answer.

[Joint counts](local_exchange.json) · [Derivation in Lean](LocalExchange.lean) ·
[Enumeration](local_exchange.py) · [Independent checks](test_local_exchange.py) ·
[Distance and boundary test](LENS.md)

## What the two pairs report

Use the [15 named origins](ELIGIBILITY.md) of Level 202
`20261216-v5-r13952-02`, shot zero, manifest SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
Add 1597150000 to each short address. The [seven receivers](README.md)
identify the same origins. The frequencies below come from **fresh**
primary trials with the registered order, initial loads and charges,
positive colour 1 and zero initial electric links. The archive supplies
the registration. Never combine probabilities from different stops
as though the observer recorded all of them on one copy.

Each pair reports its two incoming loads and the signed transfer.
Call the unequal-load results **stay** or **move**. Call two singles
**ready**. For 7 (785 → 787), the unequal loads are 2,1. For 11
(790 → 796) retain trials in which 790 enters its second appointment
with load one. This is locally equivalent to $E_4=3$. Then the unequal
loads on 11 are 1,2. The guard passes with probability 1/4.
Both contacts are last at their endpoints in this panel.

Match attempts across the pairs. These are exact masses with common
denominator 4,096 **after** the guard.

| 7 / 11 | Stay | Move | Ready |
|---|---:|---:|---:|
| Stay | 512 | 512 | 512 |
| Move | 512 | 512 | 512 |
| Ready | 512 | 512 | 0 |

The two pairs cannot both receive the single shared by their branches.
The [local split proof](../action/completion.md) explains the eight
outcomes. Removing the guard on 7 alone still gives the same proportions.

## A bound and a measurable coefficient

Let $q=(3/8,3/8,1/4)$ be either reference marginal and $p=(a,b,c)$
the observed fractions after reweighting. Let $H$ be the Shannon entropy
of the three reported outcomes. Given the local answer, the partner has
$N=3,3,2$ possible replies, respectively. In nats,

$$
H(p)+\mathbb E_p\ln N=\ln 8-D(p\Vert q),\qquad
H(p)-H(q)=(c-1/4)\ln(3/2)-D(p\Vert q).
$$

[Lean](LocalExchange.lean) verifies both identities, nonnegativity of the
gap and the derivative $dH=\ln(3/2)\,dc$ for every normalized direction
at $q$. The joint distribution is uniform on its support, so its entropy
derivative is zero. The difference is the change of mutual information.
Reporting the sum of two marginal changes as the joint change would
double count shared information.

**A separate detector.** In a ready trial the sharp terminal stocks
and link are 51 and zero on 7, or 45 and zero on 11. Reprepare these
records on an isolated pair and ask for a terminal charge change after
one continuing visit. Count a blocked start as zero. The two active
charges differ, so the expectation of the exchange part of the
[generator](../../SPEC.md#release-and-detection) on this sharp input
is $g$. The mean assigned to this particular test per guarded start
is $K=g c$. Observer 0's separate [return histories](../action/hidden_price.md)
on the same contacts constrain $g$ and the coefficient $\chi$ of
squared link field. For charge difference $j$ and zero starting field,

$$
w^2=g^2+(j^2\chi/2)^2,\quad p_j=(g\sin w/w)^2,\quad
R=p_jc,\quad dH=\frac{\ln(3/2)}{p_j}dR
=\frac{\ln(3/2)}{g}dK.
$$

| Pair | $j$ in thirds | Hit if ready | Hits per guarded start | Nats per change in hit fraction |
|---|---:|---:|---:|---:|
| 785 and 787 | 4 | .4990462653 | .1247615663 | .812480 |
| 790 and 796 | 3 | .4996980763 | .1249245191 | .811420 |

The two actions give the same **0.516254** nats per radian of assigned
exchange. Five relevant observer-0 calibrations with $10^{-9}$ input
rate error predict the conditional rates within $10^{-5}$ under the
separate stock, short-phase and common-field assumptions. These are
computed probabilities. The apparatus must preserve the same price
and exposure across the comparisons. No proper second is used.

**Control on conditioning.** Split by the outgoing field at 2. Both
halves retain the reference proportions at 11. Split instead by the
field at 10. The proportions become (2,2,1)/5 or (1,1,1)/3. The local
slopes become $\ln 2$ or zero. Keep this pooled reading distinct from
the [entropy of the signed field](DETECTOR.md).

For any reference with stay and move equally likely, the derivative
per ready fraction $c$ is $\ln((1-c)/(2c))$. It changes sign at $1/3$.
A common rule for a contact does not give one slope across preparations.
The positive coefficient here applies at $c=1/4$.

## Can one count the entire field instead?

The answer changes. Use the 98 matched pairs in [signed order](ELIGIBILITY.md),
numbered from zero by the word with $J=0$. Move probability between
the two members of each pair, holding the conditional public histories
within each word fixed. For each contact $k$ consider a separate
sharp two-end copy. Let $X_k$ count an admissible pair of different
stocks. Its exchange expectation in units of $g$ is one. If the
stocks agree or a double blocks the test, score zero. Track the
squared link separately on admitted copies. This is a family of
detector tests, with no simultaneous release of overlapping pairs.

For a unit displacement toward $J=1$ in a pair with $z$ zeros, the
[exact response matrix](local_exchange.json) gives $dX_{11}=-1/(z+1)$
and $dX_6+dX_8=(4-z)/3$. The other electric fields stay fixed and
every gated squared-link mean has zero change. Primary work changes by
$d\langle J\rangle/2$. On this family the field entropy has the exact
signed representation

$$
dH_{\rm field}=
-\ln(32/27)(d\langle J\rangle+12\,dX_{11})
-3\ln(256/243)(dX_6+dX_8).
$$

Substitution gives $\ln((z+1)/z)$ for each of the three zero counts.
The eight varying columns $X_5,\ldots,X_{11},J$ have an eight-row
minor of determinant $1/186624$. The coefficients are unique in
that basis. Two independent [controls](test_local_exchange.py) explain
why the choice of register matters. Each signed move below is feasible
in units of $1/16384$ in either direction. Slopes are per unit of
probability before conditioning.

* Shift pairs (2,12,40) by (−2,3,−1). The only nonzero price readings
  are increases of 1/3 each on 6,7,10. Field entropy has **negative**
  slope $\ln(243/256)$. Even independent nonnegative weights on all
  these exchange and electric contributions cannot represent it.
  This excludes one proposed additive source on sharp copies. It
  leaves coherent interaction and other stress terms open.
* Shift (0,8,24,30,38) by (6,−6,1,−3,2). Every home's distribution of
  incident loads, signed transfers and own terminal load stays fixed.
  The same is true of the joint record of 790 and 1113. The field
  slope is $3\ln(256/243)$. Only $X_5$ and $X_6$ move, by +1 and −1.
  Total exchange and primary electric work both miss this difference.

**One extra bit suffices.** Match 790's local answer to observer 0's
terminal single flag on the same trial. Apply each row below to the
change in its probability on the original ensemble, then sum. The
three columns yield the signed transfers in the three zero-count
classes. The [test](test_local_exchange.py) checks each of 98 columns
using rational arithmetic. Multiply the results by $\ln 2,\ln(3/2)$
and $\ln(4/3)$ respectively and add to recover the field slope.
Unmatched histograms cannot supply this comparison.

| 790 | Observer 0 single | 1 zero | 2 zeros | 3 zeros |
|---|---:|---:|---:|---:|
| Stay | 0 | −7 | 24 | −18 |
| Stay | 1 | 2 | −3 | 0 |
| Move | 0 | −6 | 18 | −12 |
| Move | 1 | 0 | 0 | 0 |
| Ready | either | −4 | 3 | 0 |

**2b · Scope.** A local entropy and a signed field entropy give
distinct assignments even with the same preparation. The physical
test requires the outcome register of the specified material and
a common geometric interpretation. See [the boundary experiment](LENS.md)
for the exact calibrated requirement and commands.
