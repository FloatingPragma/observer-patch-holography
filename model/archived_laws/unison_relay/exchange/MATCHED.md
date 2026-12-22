# Who pays for a whole write in Relay?

**On 56 matched pairs, the load histories during the third write,
the recorded signs and the calibrated clock populations agree between
arms. The changes in field energy differ in all 56.** Moving a payment
between homes cannot close this balance if the payment uses only those
data. Earlier deposits, relative phases, interactions and apparatus work
remain candidates. The final OPH law is open.

This is a retrospective comparison on the [separated pair experiment](PLAN.md).
The [reader](matched.py) uses the [sealed deliveries](deliveries.npz)
and [receipts](receipts.json). [All matches and signed differences](matched.json)
include the comparisons that give zero. No new settlements enter.

## 1 · Which records match?

Take the records delivered to home 4 at consent. Each home counts
$\pi/(6\log 3)$ per active write. The third write groups comparisons
in the law. It supplies no common physical time. Each of the 816 arms
has 20 receiver seals. The reader checks the active commitment at 4
and agreement of the sealed roots. The comparison across preparations
is an external experiment.

Hold the probe charge $q$ fixed within each triplet. Compare $s=+1$
minus $s=-1$ on the prepared pair at 1 and 2. Require agreement on
every home's appointments and signs through write 3 and on all contact
words on writes 2 and 3. The opening loads and first words at the source
differ. Its first current reverses. Apply the same test separately to
triplets where 4 first departs to 3 in all three arms, including $s=0$.
The neutral arm enters this selection only. Use neither the size of the
field response nor a later survival criterion to choose the matches.

| Fresh triplets | Eligible | Matched, $q=+1,-1$ | Fourth loop in both arms | Different source-first work | Different midpoint work | Different $K+V$ |
|---|---:|---:|---:|---:|---:|---:|
| All directions and stays | 256 | 94, 93 | 184 | 108/187 | 162/187 | 166/184 |
| First departure from 4 to 3 | 74 | 29, 27 | 56 | 55/56 | 56/56 | 56/56 |

Indices 105, 171 and 178 lack a fourth loop in at least one arm.
Their third meters still count. None of the separate 16 resolution
triplets meets the whole-write match. The second row is contained in
the first. Differences below $10^{-9}$ count as unresolved.

## 2a · Why the clock populations agree

Use the [Relay exchange](../law.py), the supplied
[Spindle generator $G$](../../unison_spindle/law.py) and the
[Loom action](../../unison_loom/ACTION.md). The argument is conditional
on these instruments. These populations are implications of the recorded
preparation and transfers. The binary signs alone do not measure them.

1. All first contrasts produce full turns. Each initial link is the
   identity. Write 1 has only the unit current $s$ on 1–2. Both source
   hands reset there. Write 2 has no transfers. Both claims are checked
   against the words. In each matched pair the measured offer contrasts
   agree through write 3 to within $2\times10^{-15}$, as expected when
   equal errors are added to both arms and each offer measures the same
   level as its partner.
2. The generator $Y=i\,\mathrm{diag}(1/3,1/3,1/3,-1/2,-1/2)$ is scalar
   on each block. Products of such links stay block scalar, the ring
   gradient preserves this form and each gain adds $fY$. Thus every
   transport during these writes is a phase on each block. Opposite
   source arms have conjugate links and opposite electric levels up to
   the third opening.
3. Two hands related by block phases stay related after the identical
   free turn and offer pulse, since both operations preserve the blocks.
   Equal transfers swap them in the same places, introducing only more
   block phases. Equal read masks reset the same hands. Induction through
   each ordered contact gives equal populations in **every eigenspace of
   $G$ in the two arms**, including before each reset. Relative phases
   can still differ and can affect later signs. Populations can also
   change during a write in either arm.

There is a stronger statement at 4–3 itself. This edge has port 1.
Its turn commutes with $G$ because $G$ is the sum of the opposite
port generators on that axis plus a block scalar. The transport
commutes with $G$ too. The loads exchange, and each hand carries its
own clock populations unchanged through this contact. The
[swap identity](Work.lean) applies to any common additive stock of
load and those populations.

## 2b · Include the ring energy

Let $\Delta$ denote positive minus negative source. For each edge let
$m$ be the midpoint of the third opening offers, $c$ the third close
and $f$ the recorded gain of the lower home. The same $f$ occurs in
both arms. The common meter errors cancel in each difference. The two
[source work conventions](../../unison_loom/ACTION.md#work-and-stability)
give

$$
\Delta W_{\rm first}=f\cdot\Delta m/6,\qquad
\Delta W_{\rm mid}=f\cdot(\Delta m+\Delta c)/12 .
$$

For a whole-write comparison take $K=\|e\|^2/12$ for the central
electric coefficients and $V$ the calibrated ring potential. Both
agree between arms at the third opening by conjugacy. Let $r$ be the
positive arm's electric coefficient after the loop kick alone. The
third closing coefficients are $f+r$ and $f-r$. Their difference
is $\Delta c=2r$. The fourth real loop traces read the links after
the third drift, before the fourth field update. The fourth gains
need not match. With five links per loop the paired result is

$$
\Delta K=f\cdot\Delta c/6,\qquad
\Delta V=-\frac{6}{25}\sum_a
\Delta\,\Re(L_{3,a}+L_{2,a}) .
$$

**Fresh index 0**, arms `1-0-2` and `1-0-0`, has $q=+1$. Both
settled in five writes. The gains on edges $(3,17,18,19)$ were
$(1,-1,-1,1)$, all others zero.

| Comparison | Positive minus negative |
|---|---:|
| Source first | −0.044284602 |
| Midpoint source | −0.073828300 |
| Kinetic energy | −0.103371999 |
| Potential energy from fourth loop reports | +0.035191281 |
| Total $K+V$ | **−0.068180718** |
| Staggered $H_*$ with calculated loop correction | −0.073441374 |

The smallest absolute $K+V$ difference across the 56 was 0.008439.
The precision is specific to common-error comparisons. A single observer
in one run has noisy meters. The staggered expression uses a model
correction, and even that expression differs from the midpoint source
by a finite nonlinear remainder.

### Independent arithmetic check

Write $C$ for the oriented edge by ring incidence and $x$ for the
coefficient in $\exp(xY)$. The central kick including the step is

$$
b(x)=\frac{12}{25}C\left(\sin(C^\top x/3)+\sin(C^\top x/2)\right).
$$

For the positive first impulse $j$ on 1–2, compute
$e=j-b(j/3)$, $x=(j+e)/3$ and $r=e-b(x)$.
Predict $\Delta m=2e$, $\Delta c=2r$ and the fourth real trace
differences from $x_\pm=\pm x+(f\pm r)/3$. The two real traces at
ring angle $a$ are $3\cos(a/3)$ and $2\cos(a/2)$. The maximum absolute
error on these comparisons was below $1.4\times10^{-14}$. For the
staggered comparison subtract
$[(f+r)\cdot b(x_+)-(f-r)\cdot b(x_-)]/12$ from $\Delta(K+V)$.

Any proposed third-write payment equal on the matched inputs misses
at least one index-0 arm by $0.068180718/2$ in the $K+V$ account,
up to rounding. This includes payments depending only on the complete
third-write load history, signs, orders, clock populations and reset masks.
It leaves open earlier preparation costs, earlier field readings,
phase-dependent interactions, external work and different definitions
of conserved energy. A separately calibrated debit or recoil on the
same crossing remains to be established.

From the repository root, use the [Relay environment](../README.md).

~~~sh
python -B -m model.candidate_laws.unison_relay.exchange.matched
~~~
