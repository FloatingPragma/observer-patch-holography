# Can an earlier return predict which observers find a vacancy later?

Yes, on a prepared face of five observers. Let one observer
start with a vacancy. A later test asks whether **one of the
two nonadjacent observers** finds the same preparation there.
The earlier readings can give a lower bound for each start.
The later test uses fresh releases. All failed checks count.

The preparation of the electric field makes a large difference.
On Level 4 with the stronger coupling the forecast gives at
least 33% from every start when all five homes share the
outgoing flux. When A alone sends the flux out, the probability
from A stays below 2%, even accepting every final parity with
one vacancy two contacts away. Both cases use the same local
matter rotation and the same rule for preparing the loop.
Their electric words differ, including on the loop.

These are finite calculations of the [Paired Seam interaction](../../../README.md).
They extend the [first contact](../README.md) to a freely
changing loop with its surroundings monitored. The five homes
are hardware addresses. No ruler yet places them in a shared
three-dimensional volume. The calculation supplies neither
unmonitored stability nor a particle species or rest energy.

## Which records are compared?

Use the [settling report](../../README.md), with the same
one-seed preparation and sphere digests. The ring starts at
observer 0, continues to A and then to C. On Level 1 it is
$(0,16,12,8,4)$. On Levels 2 through 4 multiply these addresses
by 4, 16 and 64 respectively. B is the receiver of the
[short path](../../ROUTES.md), outside the five stars.
The report gives all addresses and paths.

* Keep both parities of the first spin of the charged weak
  component at the five homes. Leave four occupations in
  those ten modes. Leave the compensating extra occupation
  in the other spin at B. Check all remaining occupations
  and all links outside the ring against their prepared
  values. During the release do **not** check the four
  occupations or any of the five internal links.
* Give each outward link $s=8p$ modulo 13, where the signed
  transfer is $p=3$ in the electric branch and zero in the
  global branch. Thus $5s=p$. Each path reaches B without
  returning through the face or its first neighbours. The
  control sends the full $p$ along the short path from A
  alone. The [path constructor](field.py) checks divergence.
* For occupations $n_j$ the observers compare their outgoing
  readings $e_j$, reciprocal copies and outward reports $s_j$.
  They must find $e_{j-1}-e_j-s_j=p(n_j-1)$ modulo 13. The
  last link fixes the remaining circulation. All 13 choices
  survive. Double and empty sites are allowed. There are
  $13\binom{10}{4}=2730$ words.
* Define five [launches](launch.py) $L_j$ with site $j$
  empty and one occupation at every other site. In ordinary,
  opposite order, the occupied spinor is
  $(\cos\theta,-\sin\theta)$ with
  $2\theta=\arctan(L_x/M)$, using the positive on-site Wilson
  entry and mixing of the first-contact calculation. On
  the 13 compatible words use the positive lowest vector
  of the sum of internal prices minus the cosine of the
  face shift. This specifies an apparatus preparation,
  without assuming a ground state of the interacting law.
  The supplied relative phases spread the phase of a loop
  equally over the links. Use the reverse spin transport
  for a forward vacancy and include the sign for crossing
  three occupations at the last contact.
* In the strict test project onto the translated launch,
  including its loop. This can be done by finding the
  empty site and undoing the corresponding preparation
  before checking the reference word. In a separate,
  more inclusive test read the occupations and signed links
  directly. The [count reader](predict.py) distinguishes
  failure, several vacancies, the starting site, a neighbour
  and either nonadjacent site. A match in the strict test
  implies membership in the inclusive subspace. The reverse
  implication need not hold.

## Two predictions using early records alone

Use the local tick of 0 from its launch flag to its readout.
The calculation supplies 0.011 transport units per tick,
matched exposure boundaries and $2^{64}$ equal spectator
checks per early exposure. At twice the duration use twice
as many checks at the same spacing. This cost is considerable.
These tick settings give no calibration of proper time.

Write $C$ for the contraction of the early release when
every check passes. The later amplitude is $C^2$ since no
intermediate measurement resolves the active modes. Prepare
a coherent control with equal amplitudes for an idle reference
$u$ and a released input $v$. Check the spectators in both
arms without revealing the arm. Record the control's $X$
or $Y$ sign in separate trials and zero on failure. The two
means give the real and imaginary parts of $\langle u,Cv\rangle$.
This needs a coherent reference, repeated identical releases
and a common phase convention within each appointment. An
overall phase of $C$ drops out of both bounds.

**Five returns.** Use the same input and reference
$v_k=\sum_j e^{2\pi i jk/5} L_j/\sqrt5$ and call the return
$g_k$. Inserting the orthogonal complement of $v_k$ and
using contractivity gives

$$
 |\langle v_k,C^2v_k\rangle-g_k^2|\le 1-|g_k|^2.
$$

The inverse discrete Fourier transform of the five actual
later returns at displacement $d$ is exactly
$\sum_j\langle L_{j+d},C^2L_j\rangle/5$, even on an asymmetric
face. Take the two components $d=2,3$ of the transform of
$g_k^2$. Subtract the root mean square of the five error
bounds from their joint norm by Parseval. The square of
the positive part bounds the probability below for a start
chosen uniformly. This last step uses convexity of squared
norm. With complex reading error $r$, project the measured
returns onto the unit disk and add $4r$ to each error bound,
$2r$ each for the square and the deficit.

**Twenty-five comparisons.** Use $L_i$ as reference for
$L_j$ and write $D=L^\dagger C L$ for the measured matrix
before sampling error. With $P=LL^\dagger$,

$$
 \|L^\dagger C^2 L-D^2\|
 \le \|L^\dagger C(I-P)\|\,\|(I-P)CL\|
 \le 1-\sigma_{\min}(D)^2 .
$$

Indeed the two squared norms are bounded by the norms of
$I-DD^\dagger$ and $I-D^\dagger D$. For an estimate $A$
within operator error $r$, reduce its least singular value
by $r$ down to zero and allow $(2+r)r$ for squaring it.
For each column take the norm of the two far entries of
$A^2$ and subtract both errors before squaring the positive
part. This gives five separate guarantees. Arbitrary
consistent rephasings of the localized preparations preserve
the ideal bounds.

The [two readers](predict.py) choose the strongest average
or the strongest minimum over nine early settings from 256
to 8192 ticks. The localized reader uses one appointment
for all starts. The reported confidence budgets are separate
per protocol and preparation. For risk 0.01 spend half on
all early means by a union bound and half on a later
one-sided test in each group. With $m$ early means in
$[-1,1]$ use at least $2\log(400m)/\epsilon^2$ independent
trials per mean, with $\epsilon=0.002$ for five returns
and $0.001$ for the full matrix. Take $r=\sqrt2\epsilon$
and $5\sqrt2\epsilon$ respectively. Given lower bound $b>0$
and $g$ groups, use at least $2\log(200g)/b^2$ new trials
per group. A frequency below $b/2$ challenges the forecast.
These Hoeffding bounds include the choice of appointment.
Repeat preparations independently, including their failures.

## What does the law predict for the comparisons?

The [projection and error calculation](PROJECTION.md) bounds
the forecasts over the whole allowed sampling error. These
are rounded outwards. The two readers may book different
times. The single-vacancy column applies to either protocol,
at any specified double appointment, and includes failed
checks as misses. It gives no joint history of continuously
observing one object.

| Level | Coupling | Uniform start, at least | Each start, at least | Single vacancy, at least | A alone routes flux, far from A at most |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 | 1/256 | .540 | .489 | .990 | .003 |
| 2 | 1/256 | .567 | .511 | .982 | .005 |
| 3 | 1/256 | .446 | .394 | .962 | .009 |
| 4 | 1/256 | .412 | .331 | .917 | .020 |
| 1 | 1/4096 | .559 | .504 | .978 | .006 |
| 2 | 1/4096 | .504 | .439 | .961 | .009 |
| 3 | 1/4096 | .280 | .221 | .919 | .019 |
| 4 | 1/4096 | .152 | .089 | .831 | .040 |

At zero signed coupling with the stronger interaction the
individual lower bound exceeds .53 on all four levels. The
two routings then coincide. Mobility by itself therefore
cannot identify the signed coupling. In the electric test
even a fixed signed coupling admits different mobility.
To attribute a frequency to a species one would have to
separate the work and response of its surrounding field,
show persistence after releasing the monitored modes and
calibrate the comparison with independent clocks.
