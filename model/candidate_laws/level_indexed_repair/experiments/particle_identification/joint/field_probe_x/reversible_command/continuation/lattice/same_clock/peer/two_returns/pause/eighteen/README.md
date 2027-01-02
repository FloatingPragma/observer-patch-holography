# What P records after the eighteenth grant

**2a and 2b · Level-indexed repair v0.1.** P received a payment
from F and none from S at the chosen contact on **both placements**.
The repair rule predicted this pair. Every clock of minimum size
and then minimum width fitted to the previous eighteen releases
predicted a different pair, if a grant advances the predictor by one
flight. All 312 assignments of the phases still fit the payment
order. The failure concerns how the grant changes P's answers.
The final law remains open.

## One contact separates four predictions

Use the [same opening](../../README.md) on the width-five Level 202
patch. P counts receipts from H. Within the complete intake containing
each H receipt, P records two bits in order, whether S paid and
whether F paid. The next issue closes the intake. The comparison
requires no synchronization with S or F.

| P | H | S | F | Contact | Observed pair |
|---:|---:|---:|---:|---:|:---:|
| 662994 | 662999 | 662829 | 663005 | 63 | 01 |
| 1728332 | 1728345 | 1728335 | 1727667 | 64 | 01 |

Start each release from the opening with 321 units at P, H and the
auxiliary donor, one each at S, X, F and Y, and all hands at zero.
Give F two units after each complete intake numbered 2, 5, 8 and
so on until k grants have been given. Keep the [earlier
releases](../NARROW.md) with k from 0 to 17 for calibration.
At k = 18 the last grant follows intake 53.

The contacts above and the four predictions were chosen before
the [new releases](books.json.gz). Also compare the entire window
57 through 104 on each placement.

| Forecast | Change from the free record | Pair at the chosen contact | Wrong pairs out of 48 at each P |
|---|---|:---:|---:|
| Branch calculation | S fixed, F two contacts ahead | 01 | 0 |
| Flight of 1/18 contact | Both one ahead | 00 | 48 |
| Flight of 5/18 contact | Both five ahead | 10 | 24 |
| Flight of 7/18 contact | Both seven ahead | 11 | 36 |

The native replay repeats each placement in both orders of
independent work. The complete books agree across orders. The
[reader](read.py) replays them through settlement and extracts the
answers twice, once by separating groups at the three issues and
once by closing each intake at the next issue. These are exact
counts on the specified preparations. They assume no independence.

### Why the two branches respond differently

The [local calculation](../LEVELS.md#a-prediction-made-before-the-releases)
applies through contact 104. Each donor can fund three issues on
each of its first 106 turns even without income. S and X repeat
after eight groups with the same excesses and next doors. F and Y
reach a pair of excesses and next doors B after two groups. In that
order B is (0,1,1,1) or (0,1,2,1) on the two placements. Four ordinary
groups restore B. Adding two units at F and running three groups
also restores B. The [finite check](../levels.py) lets the leaf
issue through up to three doors, credits any return and the donor
inputs to the middle, then lets the middle issue the same way.

Thus each grant finds B. After the last three groups the fast
branch at contact 56 agrees with the free fast branch at
$2+4\cdot18=74$. Its next answers advance by eighteen, equivalent
to two on its four-cycle. The slow inputs never changed. This
predicts the table from the free answers alone.

## Which clocks does the test cover?

Keep the [flight assumptions](../FLIGHT.md#what-changes-in-the-comparison).
Every matched internal delivery takes exactly d. Each local step
takes positive time. P and H use period T and the same six increasing
phases $0,u,v,r,s,t<T$ through contact 192 across releases and
placements. Their origins obey the direct payments. The first three
phases are issues and the last three are potential receipts.
Elsewhere local steps are free. The grant schedule is supplied.
There is no extra date for a leaf report or for granting.

At P ask for the code, or absence, at each of the six phases of
contacts 57 through 192. For phase p and contact index j starting at
zero, query a fresh copy of the same predictor at

$$
jT+p+kd.
$$

Use one preparation per placement, a time-independent Hamiltonian
bounded below and one fixed measurement returning sharp answers.
The predictor gets no other input. The shift $kd$ concerns these
queries alone. Minimize first the number of distinct occupied
energies and then their span. These are hypotheses about an
explanation of the records. No observer has measured this spectrum.

The [direct payments and S turnaround](../../CLOCK.md#what-the-books-require)
give $2d=2s-u-T=t+s-v-T$ and $r-v>2d$. The five transfers on the
first free placement give $b=v-u=t-s>u$. Indeed follow

    H51 → V32 < V33 ← U34 < U35 → D50 < D51 ← F47 < F48 → P56

where the letters here name stations, D is the auxiliary donor,
U is 663003 and V is 662996. Numbers are operation ordinals.
The date difference from H51 to P56 is d plus the four positive
local gaps. The phases give that same difference as
$t-T-u-(u+d-s)=d+b-u$. In particular $0<d/T<1/2$.

## Why eighteen preparations cost at least 864 energies

Write $D=d/T$ from now on. Use the distribution of
$X=(E-E_0)T/h$ in the preparation, with $h$ the action unit.
Write $e(x)=\exp(2\pi i x)$, $z=e(X)$ and $w=e(DX)$.
As in the [rank argument](../LEVELS.md#an-exact-price-in-distinct-energies),
use the columns

$$
e(pX/T) z^j w^k,\qquad 0\le j<40,\quad 0\le k<18.
$$

In this distribution their inner products are relative translation
overlaps up to phase. Different certain answers force orthogonal
supports and hence zero overlap, also for a mixed preparation.
The overlap depends only on the difference of query times.

* For different p, advance both queries by up to seven contacts
  so the first code is present. The other answer is a different
  code or an absence.
* At equal p the overlap is independent of p. At every tested lag
  through 39 the two sequences of eight pairs differ in at least
  one entry if the starting contacts differ modulo eight or the
  counts k differ modulo four. Use the phase of a distinguishing
  bit for both queries.

All these witnesses fit in the first 48 contacts of the window.
Thus phases are mutually orthogonal and within a phase so are
different classes $(j\bmod 8,k\bmod 4)$. Infinite energy support
already meets the bound. For finite support use the following cases.

1. If $w^4$ takes at least five values, keep $j<8$ and every k.
   Inside a class the columns differ by up to five successive
   powers of $w^4$. Polynomial independence gives 144 dimensions
   per phase.
2. Otherwise isolate one value of $w^4$ by a polynomial of degree
   at most three. Multiply the columns for $k<4$ by it. This stays
   in the same classes with $k\le15$. If $z^8$ takes at least five
   values there, the five successive powers in each j class give
   $40\cdot4=160$ dimensions per phase.
3. Otherwise also isolate one value of $z^8$ there by a polynomial
   of degree at most three. Apply both filters for $j<8,k<4$.
   The largest exponents needed are 31 and 15. This yields 32
   nonzero orthogonal functions of $(z,w)$ at fixed $z^8,w^4$.
   But differences x from a fixed energy obey $8x,4Dx\in\mathbb Z$.
   Their full solution group is a subgroup of $\tfrac18\mathbb Z$,
   hence cyclic. Its image in pairs of eighth and fourth roots of
   unity has order at most eight. At most eight different pairs
   cannot support 32 orthogonal functions.

The lower bound is $6\cdot144=864$. Suppose equality holds.
In the first case the indicated columns give a basis. In the phase
zero class $j=0$, $k=2,6,10,14$, multiplication by $z^8$ keeps all
four columns orthogonal to the rest of the basis. Divide by $w^2$.
Thus $z^8$ preserves the space of polynomials of degree at most
three in $w^4$. Apply it to the constant, then successively to
$w^4,w^8,w^{12}$. At each step a fourth degree term cannot agree
with a cubic on at least five values. Thus $z^8$ is constant.

All occupied energies differ by multiples of $1/8$ in X units.
The least possible width is at least $863/8$. Equality requires
864 consecutive eighths up to translation.

## The grid follows from the minimum width

First, all 108 residues $p/T+kD$ modulo one are distinct. A
collision between phases would align two orthogonal columns by
a whole contact shift of at most ten. For a collision in one phase
write $qD=a$ with $1\le q\le17$. Then $1\le a\le8$. Orthogonality
would require both $8\mid a$ and $4\mid q$, impossible since
$16D<8$. This also proves that the order of D is at least 18 or
infinite.

At minimum size and width, condition on a single value of z.
There are 108 consecutive X values one apart in this class.
For different phases or k differing modulo four the conditioned
inner product still vanishes. Indeed the indicator of the class
is a polynomial of degree at most seven in z, and all eight
moments needed to compute this product vanish.

Let A be the set of 108 residues. Every nonzero difference
in $A-A$ represented by such a pair is a root, after applying e,
of the same conditional weight polynomial of degree 107.
The common energy offset contributes only an overall phase.
The only possible exceptions are
$\pm4D,\pm8D,\pm12D,\pm16D$. Thus $|A-A|\le116$.

Each difference $a-b$ has at least $216-116=100$ ordered
representations by intersecting $A-a$ and $A-b$ inside $A-A$.
An exception could only arise within a phase from shifts in k
that are nonzero multiples of four. One shift accounts for at most
14 pairs per phase. Two shifts giving the same residue must differ
by at least 20, since their difference is a multiple of four and
at least 18 in magnitude. They have opposite signs and account
together for at most $36-20=16$ pairs. Three cannot fit. All six
phases therefore give at most 96 pairs, too few. No exceptions
remain.

Consequently $|A-A|\le108$. Since A includes zero, $A-A=A$.
The subgroup of order 108 on the circle is exactly the grid of
multiples of $1/108$. Vanishing moments give uniform weights within
each z class by Fourier inversion. The first seven moments of z
likewise give equal total weights to the eight classes.

### Every allowed phase assignment

Use slots of $T/108$. The phases and d are integers in these units.
The [enumeration](read.py) tries positive even u, then s with
$2s>108+u$, then $u<b<108-s$. Set
$d=s-(108+u)/2$, $v=u+b$ and $t=s+b$. Try $v+2d<r<s$.
Keep precisely the choices with all 108 translated residues distinct.

| Flight fraction | Number of choices | Smallest and largest gaps from code 2 to 3 in slots |
|---|---:|---:|
| 1/18 | 275 | 13 to 52 |
| 5/18 | 33 | 61 to 76 |
| 7/18 | 4 | 85 to 88 |

All are attained. Use an equal coherent superposition of
$X=0,1/8,\ldots,863/8$. A slot advances one orthogonal Fourier
position. The residue determines phase and grant count, then the
position determines contact modulo eight. Assign the recorded code
or absence to each position. For one fixed measurement across both
placements, take the direct sum of two clocks with the same energies.
Prepare the summand for the chosen placement and let the measurement
read each summand in its own code. This doubles the multiplicity of
each energy while preserving the number of distinct energies and
their span. The [reader](read.py) verifies repetition through contact
192 on all eighteen releases. This readout is supplied.

After eighteen grants the shift is exactly one, five or seven whole
contacts. This fixes the answers from the free book for every
readout fitted to those queries. The pair comparison uses no
measurement of an issue interval.

## Are the assignments compatible with the other payments?

Yes. For each release match issues and receipts by directed link
and ordinal. Write each local event date as the date of its issue
plus $\epsilon d$, with $\epsilon=1$ for a receipt and zero for an
issue. Consecutive local events x then y impose a strict lower
bound $(\epsilon_x-\epsilon_y)d$ on the difference of their issue
dates. Fix the prescribed dates at P and H, with P origin zero
and H origin $u+d-s$ or $v+d-s$. Both ends of each direct payment
give the same issue date.

The resulting graph of issues is acyclic on every book. Between
successive fixed dates on a path propagate the largest bound for
each starting phase at P or H, including its contact offset.
Every path between fixed dates has positive slack. This suffices
by finiteness. Increase each edge bound by a common small positive
amount less than the slack per edge on every such path. Start
unconstrained sources sufficiently early and propagate these
bounds in order, restoring fixed dates as encountered. The resulting
dates satisfy every strict inequality.

All 312 assignments pass for the **704,725** internal payments on
the first eighteen releases per placement combined. Including the
new release at each placement, all still pass for **744,502**
payments. The collector has no receipt date. Thus payment dates
alone allow the assignments whose predictions failed.

**A separate transfer check.** Under the [additional assumption
that phase proportions transfer to the source
experiments](../FLIGHT.md#what-does-the-larger-paid-network-add),
the nested opening at 1 and 2 requires $2(r-v)>108$. This eliminates
the 275 choices in the first row. All 37 remaining choices pass
the opening and both paid comparisons on the three preparations.
For the paid 7 and 16 comparison use a source period of 216 half
slots, origin zero at 16 and $2v+c-2s$ at 7, with each direct
flight $c=r-v+s-u-108$ in half slots. The smaller copies allow
other stations free local gaps. The larger paid copies check
positive recurring directed delays with their prescribed phases.
Only the proportions transfer. Flight durations on these separate
copies need no equality with P's.

## Can a larger predictor still fit?

Yes. This last comparison uses the new answers in the fit.
With all nineteen preparations the same lag test holds through
39. In the first rank case keep all nineteen k values, still with
at most five powers per class. The second case still costs 160
dimensions per phase and the last is impossible. The minimum rises
to **$6\cdot152=912$**. Thus even at arbitrary width 864 energies
no longer suffice. For equality use the same proof of a return
after eight contacts with $k=3,7,11,15$ and divide by $w^3$.
The least possible width at this size is $911/8$.

Two examples attaining both bounds use 114 slots per contact.
Each fills all residues exactly once with nineteen sets of six
questions and uses the same Fourier construction with 912 levels.

| Phases in slots | Flight / T | Gap from receipt 3 to 4 at H in slots |
|---|---:|---:|
| 0, 2, 5, 63, 64, 67 | 1/19 | 1 |
| 0, 2, 5, 63, 70, 73 | 2/19 | 7 |

Both pass all payment and separate transfer checks, using 114
in place of 108 in the source formula. An independent reading
of the interval between receipts 3 and 4 at H, when both arrive,
as a fraction of one contact would separate these two examples.
The observed pairs establish the separate branch response on these
records. An explanation by a larger clock or a separate grant
control remains possible. The comparison supplies neither an
absolute duration nor a gravitational calibration.

## Replay

Run these commands here with assertions enabled.

    python3 -IBS read.py
    python3 -IBS read.py --full
    python -IB acquire.py

The first checks the forecasts, releases and phase enumeration.
The second adds the payment and transfer tests. The last uses the
[native setup](../../README.md#replay) with NumPy to repeat the
two new releases in both orders and compare every decompressed byte.
SHA-256 of [the decompressed archive](books.json.gz) is
`316dde8371c42bd44866b5464bd60c3a3e8409a17cc811812eeeedde19f51108`.
