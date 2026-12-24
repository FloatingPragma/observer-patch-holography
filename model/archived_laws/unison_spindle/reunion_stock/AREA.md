# Can a nonlinear field reading give the boundary area?

**2b · On these preparations a single reading cannot do so within
the range of the intervening sign count.** The test allows an
arbitrary nonlinear function of the measured fields. It uses the
same [receivers, preparations and clocks](REPLAY.md) as the
[two-visit comparison](MOTION.md). No new histories enter.

## What has to be assumed?

Take the changing interior entropy to be the conditional transaction
entropy through the actual stop. Admit the two-sided changes in
[the comparison](MOMENTS.md) at common physical volume. Give the
receiver a single joint vector of the chosen electric and loop
measurements and the common calibration. The receiver can use
any fixed rule, including independent randomization. It has no
branch label, other reports that disclose the choices or value
of the perturbation parameter. Let its answer be $B=\eta A$ in
nats. Take the boundary contribution to be the expectation of
this answer. Use the same calibration on both preparations.

One candidate for the changeable boundary stock is the log count
of the intervening signs. For $n$ selected pairs its range has
width $\log(4)\sum_i |g_i|$. Even allowing **all** four intervening
signs per pair to vary from fully disclosed to fully hidden gives
width $W=4n\log 2$. This is a test of that assignment. A physical
area might instead draw on a much larger region. No bound on the
size of a physical surface follows just from counting signs.

## Finite changes of entropy and area

Let $P_0$ be the product reference, $P_t=P_0(1+tH)$, $d=s^\top r$
the positive entropy derivative and $N=\mathbb E_0 H^2$. Take $t>0$
at the admissible half-width. Subtracting relative entropy gives

$$
 S(P_t)=S(P_0)+td-D_{\rm KL}(P_t\Vert P_0),\qquad
 S(P_t)-S(P_{-t})\ge G=2td-t^2 N.
$$

The bound uses $0\le D_{\rm KL}(P_{\pm t}\Vert P_0)\le t^2 N$,
from $\log x\le x-1$ and normalization. If the two field
distributions have total variation distance at most $tL$,
every reading of width $W$ has

$$
 |\mathbb E_t B-\mathbb E_{-t} B|\le W tL.
$$

Integrate the differences in probabilities of exceeding each
threshold in the range of $B$. Averaging over an independent
random seed preserves the inequality. Because the field mixtures
are affine, first-order balance already requires $W\ge 2d/L$.
For a finite change the [two-stock theorem](../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean#L258)
and [finite_gap](Response.lean) imply the larger error in the
two balances against the reference is at least $(G-WtL)/2$.
This gives the required precision if the physical comparison
is only approximate.

## How small is the field response?

Use the [Gaussian comparison](INVERSE.md#what-even-an-optimal-decision-would-miss).
Give the decoder the more precise meter with covariance $1.49 I$.
Adding independent Gaussian noise recovers the supplied meter
under the covariance floor. Subtract the common mean and set
$u=D^\top(X-p)/\sqrt{1.49}$, $K=DD^\top/1.49$,
$m=\mathbb E_0\|u\|^2=\sum_i v_i K_{ii}$ and $v_i=p_i(1-p_i)$.
Expanding the fourth moment of independent centred bits gives

$$
 M_4=\mathbb E_0\|u\|^4
 =m^2+2\sum_{ij}v_i v_j K_{ij}^2+
   \sum_i v_i(1-6v_i) K_{ii}^2 .
$$

Let $f_t$ denote the density after scaling the noise to unit
variance and $\phi$ the standard Gaussian density. Use the
same bound $\|u\|^2\le b$ as in the earlier test. For $j\ge3$,
$\mathbb E_0\|u\|^{2j}\le M_4 b^{j-2}$. Summing the remaining
orders of the Gaussian overlap gives

$$
 \int \dot f^2/\phi\le L^2
 = N M_4\frac{e^b-1-b-b^2/2}{b^2}.
$$

Cauchy–Schwarz now gives the stated TV bound $tL$ for the pair
of preparations. This improves the earlier ceiling by keeping
the fourth moment and summing the factorials exactly.

**Even an unbounded answer has a cost.** Jensen's inequality
gives $f_0/\phi=\mathbb E_0\exp(y\cdot u-\|u\|^2/2)\ge e^{-m/2}$.
Subtract the reference expectation from $B$ and apply
Cauchy–Schwarz against $\dot f/f_0$. To give derivative $-d$,
any such reader with finite variance must satisfy

$$
 \operatorname{sd}_0(B)\ge d\,e^{-m/4}/L .
$$

The reader can include the added noise in its random seed.
Consequently the bound applies to the actual meter as well.
The deviation is over preparations and meter noise at the
reference. It is independent of the particular cumulant inverse.

## What the direct transactions give instead

Each receiver can count equal inputs in the four intervening
reports. Each equality leaves two signs possible, a difference
leaves one. Call the number of free signs $J$ and let
$B_*=J\log 2$. Conditional on the retained transactions,
$P_0(X)=e^{B_*(X)}/Z$. It follows for any distribution $P$
over the same words that

$$
 S(P)+\mathbb E_P B_* =\log Z - D_{\rm KL}(P\Vert P_0).
$$

Thus the derivative cancels at the reference and the absolute
finite error at either end is at most $t^2 N$. This is a positive
control on exactly the same comparison. It needs neither a
field estimate nor a choice of area units. The identification
of $B_*$ with the physical boundary term remains open.

## Results for the actual cuts

The first column after the field size gives the observed free
signs among the intervening reports. The remaining columns are
[calculated bounds](interval.json), in nats. They give the full
allowed width $W$ rounded up, the minimum width and standard
deviation required by first-order balance rounded down, then
a lower bound on the larger finite error for the field and an
upper bound on that error for the transaction count.

| History | Field components | Observed free signs | Allowed width | Required width | Required SD | Field error at least | Count error at most |
|---|---:|---:|---:|---:|---:|---:|---:|
| L2-826093 | 8 | 27 | 38.82 | 141 | 70 | 0.01220 | 0.000851 |
| L3-1804 | 16 | 58 | 69.32 | 523 | 260 | 0.00708 | 0.000094 |
| L3-2804 | 16 | 82 | 97.05 | 426 | 212 | 0.00730 | 0.000070 |
| L3-3804 | 16 | 64 | 74.86 | 855 | 425 | 0.01209 | 0.000093 |
| L3-41004 | 16 | 81 | 97.05 | 410 | 203 | 0.00832 | 0.000082 |
| L3-2804 | 30 | 82 | 97.05 | 105 | 52 | 0.000295 | 0.000044 |
| L3-41004 | 30 | 81 | 97.05 | 116 | 57 | 0.000958 | 0.000071 |

The last two lines use an additional angular band and different
preparation directions on the same recorded choices. The other
two L3 histories have too few disjoint pairs for that test.
The [interval reader](interval.py) counts equalities directly
in the delivered words. The [support check](test_reunion.py)
independently sums all 16,384 conditional possibilities at L2
to check the fourth moment and both finite changes. These
possible words are used solely in the calculation.

**Implication for the observer.** Keep the transaction count
available to the decoder. A repeated measurement, more of the
history or a different physical region could carry more
information. The count itself supplies no clock delay, area
or focusing measurement. To use it in the gravity theorem,
the same region and volume must be justified and an independent
geometry must have the required response.

## How much of the transaction must the observer remember?

For this one question the observer can retain a single integer.
Keep the layout, clock labels, selected pairs, outside transactions
and other conditions defining the comparison. Discard the
intermediate locations. With $g_i$ known from the retained
partners, the possible values of the free sign count $J$ follow
from the recursion

$$
 C_0=\{0\},\qquad C_i=\{j+2\pm g_i:j\in C_{i-1}\}.
$$

Each word has positive probability. The disjoint comparisons
allow every combination, so these are all and only the possible
answers. Sort $C_n$ and store the zero-based rank of the measured
$J$. The receiver can rebuild the list from the retained context.
This uses $\lceil\log_2 |C_n|\rceil$ additional bits for a
fixed-length label. The numbers are for the five primary cuts.

| History | Location choices | Possible counts | Measured count | Stored label |
|---|---:|---:|---:|---|
| L2-826093 | 14 | 4 | 27 | `01` |
| L3-1804 | 25 | 13 | 58 | `1010` |
| L3-2804 | 35 | 15 | 82 | `1101` |
| L3-3804 | 27 | 15 | 64 | `1100` |
| L3-41004 | 35 | 16 | 81 | `1101` |

**Why the number of labels is minimal.** To recover $J$ exactly
with deterministic memory, different counts must get different
labels. The same requirement follows from stationarity alone
if every two-word transfer of probability at fixed volume is
admitted. Moving weight from $y$ to $x$ changes entropy to first
order by $(J(y)-J(x))\log 2$ per unit weight. The change in the
boundary answer must cancel it. Words with the same label give
the same answer and hence must have the same count. See
[distinguish](Response.lean). The count attains the bound.
With only the tested low-order preparation changes, the minimal
memory for stationarity alone could be smaller.

For the conditional register, arbitrary word transfers are
available mathematically by extending the [one-sided
selection](MOMENTS.md#build-a-variation-using-only-disclosed-settings).
For a desired word $x$, multiply the factors $p_i+v_i W_i$
when $x_i=1$ and $1-p_i-v_i W_i$ otherwise. Conditional on
$X$ the product has mean $1_{X=x}$ by independence. Divide by
$P_0(x)$ and subtract the corresponding expression for $y$. Use
this bounded score in the same uniform acceptance comparison with
sufficiently small positive or negative parameter. The resulting
probability shifts are exactly opposite on $x,y$ alone. This
constructs conditional ensembles. It does not show they share a
physical volume, or give a second measured history.

The [checks](test_reunion.py) reconstruct the possible counts by
polynomial multiplication and on L2 also by complete enumeration.
These bits are the extra classical memory for this comparison
after delivery. They do not replace the journal required for
settlement, the observer's other measurements or a quantum memory.
