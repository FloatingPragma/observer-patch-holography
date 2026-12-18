# What two homes can tell from their counts

Observer 16 prepares the pair. Observer 0 counts what arrives. Together
they can read a clock and a cost of separating opposite signs. One contact
alone leaves two contributions tied. A visit to 3 between two exchanges
separates them. A visit to 4 tests the answer.

This is a finite calculation for [Paired Seam](../README.md). Two versions
of the law use the same local terms. The **ordered** version has a strict
order of influence. Its clock depends on the route. The **continuous**
version has a common conversion phase on a closed panel and small immediate
responses at every connected home. The experiments distinguish the two.

Run both calculations from the repository root with its Python dependencies.

~~~sh
python -m model.candidate_laws.paired_seam.local_clock
python -B -m pytest -q -W error model/candidate_laws/paired_seam
~~~

The output gives the input digests, count tables, forecasts and errors.
The [deposited small spheres](../../reciprocal_seam_v5/preparations.json)
supply wiring, enrollment flags and priority ballots, seed 2026120113,
release `20261203-electric-seams-v1`. The loader checks the archive SHA-256
on each level. The preparations below replace the stored loads and fields.
All numbers here are calculated probabilities or implications of them.
They use no archived detector outcomes or Collider simulation of this law.

## 1 · Substrate and operations

Enrol the star with centre 0 and neighbours 16, 3 and 4 or the face
$0,16,12,8,4,0$ on level 1. Each observer resolves one mode in the
chosen port block and its dual in a common supplied frame. Its count
$N=0,1,2$ gives $Z=N-1$. The operators

$$
 X=a^\dagger b^\dagger+ba,\qquad
 Y=-i(a^\dagger b^\dagger-ba),\qquad Z=N-1
$$

act as Pauli matrices on the full and empty alternatives and vanish
on the singles. The local pulse of length $s$ uses $K Z+\rho X$.
On the three means it gives a rotation $R(s)$ about $(\rho,0,K)$ at
rate $\omega=2\sqrt{K^2+\rho^2}$. The twelve port squares give $K=4,6$
for colour and weak. Set $\rho=J=U=\kappa=\lambda=1$ unless specified.
The length $s$ controls a gate in the calculation. The clock reader sees
counts. Inferring an advance from a principal angle requires a promise
that the advance lies in the first half turn.

Use opposite hopping signs, identity frames and the cyclic field of
order 13. A hop from $x$ to $y$ changes their field by $-q$ for $a$
and $q$ for $b$. Both ends agree after sign reversal. The centre
charges are $2,-3$. The repair charge is 1 in both blocks. Write
$H_0$ for the generator with the local pulses removed. On each link
the hopping commutes with the sum of the two ends' Pauli vectors by
the [pair cancellation](../README.md#why-use-opposite-signs).
The imbalance $D=N_a-N_b$ and electric and loop terms commute with
each local vector. Thus common rotations pass through every exchange.

[Panel](panel.py) enumerates **all** occupations and Gauss fields of
one active mode and its dual, including singles. The star has 70 words,
the face $252\cdot13=3276$. Fixing the cut flux leaves a tree on which
the divergence determines every other field. For the common rotations
one may put the remaining modes in their empty preparation in the frame
with the pulses removed. They stay empty there. The reduced calculation
also applies with the full set of modes in that preparation when the
pulses at the ends of every exchange have accumulated equally in each
block. The tests with unequal local histories use the one-mode panel.

### An ordered contact

For each [visit](ordered.py) of length $s$, first apply the diagonal
cost $[U(D_x^2+D_y^2)+\kappa e_{xy}^2]/2$, then the pure exchange with
strength $J$, then the two local pulses, each for $s$. Apply the face
term after its perimeter has been served. Other links wait. This is a
choice of discrete dynamics. Exponentiating the sum of the same terms
gives a different law.

A signal has to follow the ordered contacts. For instance, with no face,
16 can affect 3 through visits $(16,0),(0,3)$. In the reverse order the
reduced reading at 3 is independent of 16's choice on a product preparation.
There is no later operation at 3. The [order test](test_ordered.py)
compares both full count tables.

One control equalizes the accumulated pulses. Before a visit, the two
homes compare their pulse totals and the one with the smaller total
applies the difference in isolation. Inductively each exchange then
sees equal rotations. All pulses can be moved to the end of each
home's history. This uses a supplied local controller and matched pulse
lengths. It keeps every exchange probability fixed.

## 2a · Weighing the cost of separation

### Two counts per shot

On fresh copies start empty with zero field. Either leave 16 empty or
put one neutral pair there. In the [count experiment](echo.py), take
equal visits with $s=0.22$. Use the equalizing control. Keep every
outcome. Read 16 and 0 at the end of each word. The first visit is
$(16,0)$. For the return, insert $k$ visits by 0 to fresh homes
before repeating $(16,0)$. Take $k=0$ and $1$ (visit 3). Withhold
$k=2$ (visit 3 and then 4).

For the empty launch let $C_j$ be the mean of $-(Z_{16}+Z_0)/2$
after $j=1,2$ consecutive visits. The empty preparation stays empty
under the exchange. Rotating back gives
$C_j=(K^2+\rho^2\cos(j\theta))/(K^2+\rho^2)$ with $\theta=\omega s$.
Thus the [first reader](coincidence.py) obtains the clock from

$$
 \cos\theta = \frac{1-C_2}{2(1-C_1)}-1.
$$

For the pair launch let $P$ be the probability that **both** count one
after the first visit and $Q_k$ that probability on return. Single
occupations are invariant under the local pulses. Put $p=\sin^2(Js)$,
$d=1-2p$ and $h=\cos^k(Js)$. The law gives

$$
\begin{aligned}
 P&=2p(1-p),\qquad d=\sqrt{1-2P},\\
 L_k&=s\left(U+\kappa q^2/2+kU/2\right),\\
 A&=1-p-ph^2,\qquad B=dh,\\
 Q_k&=P\left(A^2+B^2+2AB\cos L_k\right).
\end{aligned}
$$

To see why, put $c=\cos(Js)$ and $t=\sin(Js)$. In the frame without
pulses the two carriers hop with amplitudes $it$ and $-it$. For a
coincidence on return neither can leave along a side link, since each
side home is visited once. Staying at 0 through those visits costs
one factor $h$ per carrier there. Only a split pair pays an imbalance
at 0 on each side visit. The field on each fresh link starts at zero.
On the last visit a split pair pays the two imbalances and the field
cost. Just before the last exchange, the coefficients with rows for
$a$ and columns for $b$ in home order $16,0$ are therefore

$$
 \begin{pmatrix}
 c^2&-ict h e^{-iL_k}\\
 ict h e^{-iL_k}&t^2 h^2
 \end{pmatrix}.
$$

Apply the two hopping matrices once more. The off-diagonal entries are
$\pm ict(A+B e^{-iL_k})$, giving the formula. The electric field is
fixed by the two positions on this tree.

Choose $0<2Js<\pi/2$ and $0\le L_k\le\pi$. From $P,Q_0,Q_1$ the
observers infer $L_0,L_1$. They obtain $Us=2(L_1-L_0)$,
$\kappa q^2 s/2=L_0-Us$ and predict $L_2=2L_1-L_0$.
Dividing by $\theta$ gives the two costs per conversion radian.
The pulse lengths, port weights and charges never enter the reader.
The electric reading determines the product $\kappa q^2/2$. Its
factors and the sign of $q$ remain tied.

| Block and rule | Imbalance per radian | Electric per radian | Forecast for $Q_2$ | Calculated $Q_2$ |
| --- | ---: | ---: | ---: | ---: |
| Colour, centre | 0.12127 | 0.24254 | 0.23104 to 0.23473 | 0.232892 |
| Weak, centre | 0.08220 | 0.36990 | 0.16097 to 0.16359 | 0.162279 |
| Colour, repair | 0.12127 | 0.06063 | 0.26118 to 0.26575 | 0.263503 |
| Colour, repair with $U=1/2,\kappa=2$ | 0.06063 | 0.12127 | 0.26880 to 0.27296 | 0.270926 |

The two repair settings give **identical** records on the isolated link
from the empty and pair preparations for any number of visits. In the
frame without pulses the separated configurations cost $U+\kappa/2$,
equal for the two settings. The other configurations cost zero. The
third home breaks this equality and the fourth tests it. The forecasts
use absolute error $10^{-4}$ in each input and round the bounds outward.
The two cost columns give the ideal readings.

### What reading the link destroys

The return test uses one more number from the **same shots**. Let $v$
be the mean $Z_0$ for the pair launch after two visits with $k=0$.
The transfer of the mean occupation per carrier is
$g=2p(1-p)(1+\cos L_0)$. This follows by adding the probability for
both carriers to reach 0 and half the coincidence probability.
Consequently $v=(2g-1)C_2$ and the records must satisfy

$$
 d^2(v+C_2)-C_2 Q_0=0.
$$

Suppose the ends record the electric field before the second exchange,
keeping every value and its opposite. This removes interference between
the two split alternatives and the zero field. One split at the first
visit stays split with probability $p^2+(1-p)^2=1-P$. The two
coincident positions at zero field retain their relative phase and
contribute $P d^2$ to the second split probability. Thus $Q_0=P(2-3P)$
and $g=P$. The left hand side becomes $-C_2P^2$. The test rejects that
instrument at the stated precision for both blocks. The coincidence
probability by itself would fit a spurious cost. A zero contrast or an
unresolved exchange leaves the instruments tied.

### An independent comparison with local pulses

Use a second instrument. Before sending and after receiving, each home
applies a local pulse of length $0,u,2u$ on separate trials. Take
$u=0.21$ and vary it in the controls. Form a table $M$ of half the
difference of the receiving $Z$ means for full and empty launches.
Rows index receiving settings. The local table $M_0$ has no contacts.
Writing $z=(0,0,1)$, the launch columns are $R(ju)z$, the receiving
columns $R(-iu)z$. Both sets have the same Gram matrix
$G_{ij}=(M_0)_{|i-j|,0}$. Hence $\|G^{-1/2}M v\|$ reads the length
of the response to any linear combination $v$ of launch columns.

On aligned trees, a pair launched against the empty background gives
a superposition of the vacuum and one pair in the frame with pulses
removed. The longitudinal response has length $g$, the expected fraction
of carriers at 0 from the pair. A transverse response is the coherence
between vacuum and pair. Only a pair together at 0 leaves the rest
indistinguishable from vacuum, including the electric field. Thus the
length for a transverse unit launch is the magnitude $r$ of the amplitude
for both to reach 0. Local rotations preserve lengths. Read $g$ from
column zero. Read $r$ by subtracting $G_{10}$ times column zero from
column one and dividing its length by $\sqrt{1-G_{10}^2}$. The single
occupation probability at 0 must be $2(g-r^2)$. Extra unobserved
records on return would invalidate this last step.

After one contact $g=r=p$. After two, with no side visit,

$$
 g=4p(1-p)\cos^2(L_0/2),\qquad r=4p(1-p)\cos(L_0/2).
$$

The [second reader](return_map.py) checks these two inferences against
one another. It reads $\theta$ from the one-contact table relative to
the local table by the trace formula below. For $k$ side visits the
lower right entry after the last exchange has magnitude

$$
 r_k=p(1-p)|1+h^2+2h e^{-iL_k}|.
$$

Squaring gives $(r_k/[p(1-p)])^2=(1-h)^4+8h(1+h^2)\cos^2(L_k/2)$.
This recovers $L_1$ from the third home and predicts $r_2$ with both
side visits. The two readers use the same generator and different
observations. The second uses no coincidence probabilities to fit its
phases.

To predict later visits on the isolated link, decompose the initial
pair into equal symmetric and antisymmetric parts. The symmetric part
is fixed. The antisymmetric part couples to the antisymmetric split pair.
Choose the sign of the latter so the two by two step is
$e^{-2iJs X}\operatorname{diag}(1,e^{-iL_0})$ in that basis. Starting
at $(1,0)$, let $l$ be its first component after $m$ visits. The amplitude
at 0 is $(1-l)/2$. Its real part is $g$ by normalization. The probability
of one occupation measured at 0 after seven visits is 0.128359 for
colour and 0.171247 for weak under the centre rule. Both fall inside
the forecasts from one and two visits. The [tests](test_return.py)
also change $J,U,\kappa$, the pulse lengths and the detector settings.

## 2b · Clock comparisons on ordered routes

### A first visit and its limits

Start with diagonal electric fields and defer each face operation until
all its links have been used. Each unused link stays diagonal in its
electric basis. On reuse the two ends can enforce this condition by
recording the field. For a signed source, write $m_x$ for the vector
of differences in local Pauli means divided by two. Each such contact
gives

$$
 m_x'=R(s)((1-p)m_x+p m_y),\qquad
 m_y'=R(s)(p m_x+(1-p)m_y).
$$

Indeed the two entries of $(a,b^\dagger)$ have the same hopping matrix
because the signs and shifts are opposite for $a,b$. Each quadratic
local mean after exchange has two diagonal terms with weights $1-p,p$
and cross terms shifting this field once by $\pm q$. The latter trace
to zero on a diagonal link. All diagonal costs and the final loop
commute with the measured vectors. The reasoning works mode by mode.
It rules out inferring $U,\kappa$ from these **first moments** on
this domain. Coherent reuse breaks the reduction. On the star, after
two visits of length 0.53, recording restores the predicted table to
$10^{-11}$. Without recording the largest entry errors exceed 0.05
and 0.36 for colour and weak.

A history takes the crossing or staying term of each visit that touches
it. Its weight $w$ is the product of those factors. Its accumulated
length $l$ includes stays and isolated pulses. The resulting transfer
has one singular value $P_*=\sum w$ along the common axis and two equal
ones $|F|=|\sum w e^{i\omega l}|$ transverse to it. The [reader](reader.py)
takes the singular values of $G^{-1/2} M G^{-1/2}$. The two orthogonal
changes of basis leave them unchanged. At positive signal the visibility
$|F|/P_*$ equals one exactly when all positive histories agree in phase.
If both clocks have unit visibility for the same histories, the lengths
agree exactly since $\sqrt{37/17}$ is irrational. Finite errors alone
cannot exclude arbitrarily long aliases.

On the pentagon, enrol visits in the order $0$ to $16$, $0$ to $4$,
$16$ to $12$, $4$ to $8$, $8$ to $12$, with lengths
$(u,v,w,z,t)=(0.68,0.56,w,0.44,0.80)$. The two routes from 0 to 12
have lengths $u+w+t$ and $u+v+z+t$ with weights
$a=p_u p_w(1-p_t)$ and $b=(1-p_u)p_v p_z p_t$. Measure the five
$p$ values on fresh isolated links. Then
$P_*^2-|F|^2=4ab\sin^2(\omega(w-v-z)/2)$.
For $w=1$ the phases agree. With $w=1.19$ and input error $10^{-6}$,
the principal differences are in $[1.5565,1.5771]$ for colour and
$[2.2656,2.3597]$ for weak. Adding $\pi$ to $w=1$ preserves every
exchange probability and reduces visibility. The equalizing control
restores visibility while keeping the signal strength.

### Can an exchange check the conversion clock?

Calibrate on 16 and 0 on the star using only $C_1,C_2,P$.
Set $a=2Js$. Since $2P=\sin^2 a$, a reference on $0<a<\pi/2$
gives $a$ and the two empty readings give $\theta$ as above. Store
the ratio $b=\theta/a$ and contrast $r=(1-C_1)/(1-\cos\theta)$.

On the pentagon, give the [route reader](route_clock.py) the five
ordered contacts and their split rates measured on separate fresh
links. Withhold the readings after the entire route. Use the same
order as above with lengths $(0.68,0.56,0.70,0.44,0.63)$. The reader
receives no lengths. On the short exchange branch each split rate
gives $a_i$, hence the crossing probability $\sin^2(a_i/2)$ and
conversion advance $b a_i$. With no extra pulses, predict half the
difference of the full and empty launch means at 12 from source 0,

$$
 \sum_{\gamma} w_\gamma
 \left(1-r+r\cos\left(b\sum_{i\text{ on }\gamma} a_i\right)\right).
$$

The inner sum includes stays. The reader bounds the cosine at both
ends and every interior extremum. At input error $10^{-5}$ the colour
forecast is 0.107449 to 0.107521 and the weak forecast is 0.116630
to 0.116686. The full calculations give 0.107485 and 0.116658.
Shortening every visit by a quarter preserves agreement. Changing
$J$ to 0.93 after calibration breaks both forecasts by over 0.001.
Calibrating on that same changed law restores them.

**Counting whole turns.** Adding $\pi$ to the visit from 16 to 12
preserves every split rate at unit $J$. The short exchange assumption
then fails. To distinguish the alternatives, take the empty count
mean on each fresh link in **both** blocks, using the same exposure
as for the split. At unit settings the three ideal comparisons give

$$
 \cos(2a)=1-4P,\qquad
 \cos(\sqrt{17}\,a),\qquad \cos(\sqrt{37}\,a).
$$

The last two follow by removing the respective contrasts. These
three numbers determine $a\ge0$ uniquely. If two advances agree
in all three, for each frequency either their difference or their
sum times that frequency is a multiple of $2\pi$. Two frequencies
must use the same choice. Their ratio is irrational, so that difference
or sum vanishes. Nonnegative advances must coincide in either case.
This statement uses the exact rates of the specified law.

At finite precision there is no such guarantee on an unbounded
interval. For instance, partition the two port phases modulo $2\pi$
into arbitrarily small boxes and consider advances $a=n\pi$.
Two arbitrarily distant integers occupy the same box and the split
counts agree. The finite reader needs a declared range. It enumerates
both branches per half turn of the exchange hand and discards an
interval only if the predicted empty reading misses the observed one.
It uses the measured ratios and contrasts, including their errors.
An unresolved interval choice stops the forecast.

In the extended visit test, use $0<a_i<64\pi$ and absolute error
$5\cdot10^{-6}$ around the calculated readings. The colour reader keeps
3, 2, 3, 3 and 2 intervals on the respective links. The weak reader
keeps 4, 3, 3, 3 and 3. Their intersection gives one on every link,
and both route predictions cover the withheld readings. Doubling the
input error leaves two intervals on 0 to 4 even with both banks.
These are conservative interval counts. They certify uniqueness of
a branch when only one survives and the true settings lie in range.
The [controls](test_route_clock.py) retain the failed short forecast.
This checks two mechanisms on matched preparations. A common rescaling
of all rates and inverse rescaling of the exposure leaves the full
gate products invariant.

### Counting the histories on the four complete spheres

The [enumeration](histories.py) takes the two enrollment flags and
decreasing ballot order of the deposited contacts. It verifies
reciprocity and the relative order of every pair at each home against
the stored bookings. Gaps in booking labels have no effect. Disjoint
visits can commute. Each visit uses $\pi/4$, so each path taking $j$
exchanges or stays has weight $2^{-j}$. Distinct counts give distinct
phases for either block. The table counts ordered pairs of sender and
receiver including self. The last column counts extra local pulses
of the same size in the equalizing control.

| Level | Homes | Visits | Reachable | Multiple counts | Extra pulses |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 80 | 105 | 723 | 89 | 203 |
| 2 | 320 | 411 | 2807 | 229 | 682 |
| 3 | 1280 | 1671 | 11753 | 754 | 2784 |
| 4 | 5120 | 6789 | 48765 | 3616 | 11665 |

The tally propagates sets of counts by union after adding each local
pulse. An independent tally of multiplicities checks every source on
level 1. One example per level also checks the matrix product. The
equalizing control gives a single count at each receiver for every
reachable source. These counts describe the supplied gates. No home
has measured a proper duration from a booking label.

## 2a and 2b · Continuous comparisons without matching the local detectors

Use the uniform trace on the active Gauss panel before the first
count. This is the maximum entropy reference on the specified panel
with only its support fixed. Take a fresh preparation for each shot.
The source counts, applies a forward pulse and releases the whole
closed panel under the sum of the generators. The receiver applies
its own forward pulse and counts. Keep all nine count pairs. The
table $M_{yx}$ holds the means of $Z_y Z_x$ at three settings per
home. The [calculation](comparison.py) uses different settings for
sending and receiving and varies them by home. The reader receives
no pulse lengths or detector axes.

Let $A_x$ contain the three launch columns and $B_y$ the three reading
columns as above. Write $c_{yx}(s)$ for the $Z,Z$ correlation in the
frame with pulses removed. Then

$$
 M_{yx}(s)=c_{yx}(s) B_y^{\mathsf T} R(s) A_x.
$$

Indeed the first number projection acting on the trace, weighted by
the outcome, inserts $Z_x$ divided by the dimension of the panel.
For the transport generator $H_0$ all three common spin rotations
commute with evolution and preserve the Gauss subspace. The matrix of
correlations must therefore commute with all rotations in three
dimensions. It is scalar. Restoring the common pulse gives the formula.
The star calculation checks direct number projections. The
[face calculation](sectors.py) diagonalizes the pulse by a common
rotation and computes longitudinal and transverse correlations
separately. The tests compare the two calculations on the star.

### One forecast and two clocks

Take $a,b,c=16,0,3$ on the star and $0,16,12$ on the face. The matrix

$$
 M_{cb}(t) M_{bb}(0)^{-1} M_{ba}(s)
$$

is proportional to $M_{ca}(s+t)$ by cancellation of the detector
matrices. There is no intervention at $b$ during the last trial. Use
$s=0.34$ and $t=0.43$. Choose the entry with the largest predicted
magnitude and read that entry alone to set the strength. The other
eight agree within $10^{-12}$ on both panels for both blocks.
A different strength at every booking is allowed.

For the same two fixed banks form $Q=M_{ba}(s+u) M_{ba}(s)^{-1}$.
Divide by the real cube root of $\det Q$ to remove even a negative gain.
The result is similar to $R(u)$. Its trace is $1+2\cos(\omega u)$, as
is the normalized inverse trace. At $u=0.17$ the remote and local
comparisons give 1.401856 and 2.068139 radians for colour and weak.
The inferred ratio agrees with $\sqrt{37/17}$. Altering the charge
rule changes the strength and preserves the angle. Reversing the dual
hopping sign or raising the home cost at 0 by one breaks the star
forecast at input error $10^{-9}$. The weak home defect survives the
forecast test at $10^{-7}$. Zero hopping removes the remote signal.
Zero conversion leaves the three settings dependent.

### Who can reach whom

In the [survey](survey.py), remove the detector pulses and compare
one mean $Z_y Z_x$ per ordered pair. For a finite connected graph,
the common variance $v$ is the normalized trace of $Z_x^2$. The
Gauss constraint gives the same number of field choices for every
allowed matter word since a spanning tree fixes the fields after
choosing the cycle fluxes. The matter condition on total charge is
symmetric in the homes. Write $f_{yx}=c_{yx}/v$. For distinct homes
at graph distance $d$, with $n$ shortest paths,

$$
 f_{yx}(s)=n (Js)^{2d}/(d!)^2+O(s^{2d+2}).
$$

To prove this, cut around the source at radii $0,\ldots,d-1$.
A term of the trace expansion with no hop across a cut vanishes.
Rotating every pair inside by $\pi$ about $X$ changes the sign of
the source tag and preserves all other factors after grouping the
hopping by link. A term with an odd number of hops across a cut
vanishes by fermion parity inside. A hop crosses at most one such
cut. The terms of degree $2d$ therefore contain hopping alone.
The response is even since the transport matrix is real.

For pure hopping the field shifts commute. In a joint shift basis
each number evolves by the one-body hopping matrix. Its diagonal
coefficients are squared transfer amplitudes. Off-site bilinears
have zero trace against a number tag. Only the occupation at the
tagged home contributes, since exchanging the empty and full pair
there changes the tag's sign. Each shortest path contributes a
product of shifts with coefficient of magnitude $(Js)^d/d!$.
Distinct paths shift at least one link differently. Their cross terms
vanish in the electric basis since $q$ is nonzero modulo 13.
The two occupations contribute equally to the variance. Conservation
of the summed tag gives the diagonal coefficient $-\deg(x)J^2$ at
second order.

At unit settings and degree at most three the second-order remainder
is at most $370.5625\,s^4$. Here are details of the bound.
Use the Hilbert-Schmidt norm on the constrained subspace and
$L=[H_0,\cdot]$. The diagonal coefficient gives
$\|LZ_x\|/\|Z_x\|=\sqrt{2\deg(x)}$. The loop commutes with the first
commutator. The hopping commutator on this operator has norm at most
six times its norm. In each shift basis the one-body hopping norm is
at most three by the row sum. Its commutator on bilinears has only
differences of those energies. The polynomial with these differences
as roots still annihilates the operator after restriction to the
invariant Gauss subspace. The restricted commutator is self-adjoint,
so the same bound holds. The diagonal commutator multiplies each
one-hop entry by an energy difference. A hop changes two imbalances
by opposite units, costing at most 19 in magnitude even with ten modes
of each sign per home. Shifting a centred field by at most three changes
$e^2/2$ by at most 13.5. Thus
$\|L^2 Z_x\|/\|Z_x\|\le(6+19+13.5)\sqrt6$. Apply the cosine remainder
$|u|^4/24$ in the spectral basis and Cauchy-Schwarz to the two tags.

For $0<s\le0.015$ the remainder is below $0.1s^2$. The local rotation
multiplies the entire row by the same positive factor. Each home needs
at least one enrolled contact. Relative to the largest remote signal
in its row a neighbour has magnitude at least $9/11$ and any other
home at most $1/9$. The reader requires the half-maximum decision to
survive the error intervals and both ends to agree. At $s=0.015$
and input error $10^{-5}$ the colour readings recover both graphs.
Error $10^{-3}$ leaves the contacts unresolved.

A correlation alone need not transmit a choice. On the star, pulse
the sender only after the empty count in one batch and only after
the full count in another. Repeat that count before release. The
probability of a local flip under a pulse of length $u$ is
$r=\rho^2\sin^2(\omega u/2)/(K^2+\rho^2)$. The two preparations
weight the initial trace by $1\pm r Z_x$, since a flip exchanges
equal-rank sectors. Hence half the difference in the receiver means
equals $r$ times the tag comparison. The [control](test_contacts.py)
checks this against both local measurement stages, retaining all
failures. The small response at arbitrary positive short exposure
precludes a strict first arrival from this continuous law on these
connected panels. Recovered contacts measure adjacency here.

## Resolution and scope

Each stated input error $\epsilon$ bounds each recorded mean
simultaneously. The numbers are sensitivity tests. For $m$ means in
$[-1,1]$ from independent releases per setting, a sufficient number
per setting at failure probability $\alpha$ is
$\lceil2\log(2m/\alpha)/\epsilon^2\rceil$ by Hoeffding and a union
bound. The tighter tests would be expensive sampling experiments.
The [coincidence reader](coincidence.py) propagates the full input
intervals. The tests perturb all six inputs together at every corner
of their error box.

For the table comparisons the operator error is at most
$\delta=3\epsilon$. For observed quotient $\hat Q=\hat A\hat B^{-1}$
the error is bounded by
$\delta(1+\|\hat Q\|)/(\sigma_{\min}(\hat B)-\delta)$ by multiplying
the difference by the true denominator. The trace error is at most
three times this. Bound each singular value of the two tables by
$\delta$ to bound the absolute determinant ratio. Invertibility
fixes its sign throughout the box. The relay uses the product error
and then the interval for its one scalar. An unresolved pivot, dependent
bank or incompatible pair of trace intervals stops the inference.

For the equal banks, whitening with the observed Gram matrix gives
a Gram error at most $b=\delta/\lambda_{\min}(\hat G)$. Each true
singular value lies between $(\hat s-b)/(1+b)$ and
$(\hat s+b)/(1-b)$ by bounding the change of both bases and the
additive table error. A single column has whitened error at most
$\sqrt3\epsilon/\sqrt{\lambda_{\min}(\hat G)}$ and the orthogonalized
column at most three times that before normalization. The corresponding
length factors are $\sqrt{1\pm b}$. For the later link forecasts each
unitary step contributes at most the error in its mixing and separation
angles by telescoping the product. Numerical tolerances protect against
rounding in these examples. The estimates address input uncertainty
and do not certify arbitrary floating point conditioning.

The shared facts are the counts, the order of the enrolled contacts
and the comparisons above. A1 supplies the finite carrier. A2 uses
the specified frame and reciprocal electric readings. The single-panel
trace does not establish A3 on an overlapping cover. The controllers,
short branches, preparations and mode selection are inputs. Transport
of a phase alone is blind to changes of electric cost at fixed gate
length. A test of proper time needs independent moving instruments and
matched signal returns. Neither version establishes a common physical
range, redshift, charged species or rest energy from these records.
