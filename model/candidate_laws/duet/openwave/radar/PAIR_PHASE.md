# Two opposite probes cross one written edge in the same direction

**Observer 15 measures opposite signed responses on two successive
visits. At cancellation the phase readers at 6 and 15 find that both
probes respond to the writer in the same sense relative to their ready
ticks.** Reversing only the negative probe's writer phase reverses the
joint test. The two probes use one physical clock question and the same
strict encounter. The test uses the native tag-0 launch at each
home and requires no alignment of their unknown phase origins.

[Replay and probabilities](pair_phase.py) · [Neutral calibration](RELATIVE.md)
· [Separate clock references](../RETURN_REFERENCE.md)
· [Two detectors at cancellation](../SECOND_PHASE.md)

## 2a · The preparation and the matched records

On L0 use the [two circuits](BILL.md) with two laps each. The writers
at 4 and 14 have signs $+1,s$ with $s=\pm1$. Their respective partners
at 7 and 13 have the opposite signs. From the opening put sign $t$ at
11 and $-t$ at 12. Give both 23 half units of reserve and the native
tag 0 ray at their own home. This is a supplied preparation. The other
homes start with 38 halves and upper tag 4. Complete both circuits and
cancel each writer with its partner, retaining tag 4 on each new single.

After this preparation match consecutive entries on every participating
home's list through its last named question. Disjoint contacts may occur
in either order consistent with those lists.

1. Face 2 offers payment to 7. Require 7, 16 and 17 to wait. Let
   $k,\ell$ be the answers at 11 and 12, zero for wait and one for
   ready. Thus all four cells have one shared question with no payment.
2. The lead moves 11→16→6→0→1→5→15. The rear follows
   12→11→16→6→0→1→5. Then the lead moves 15→6 and the rear
   moves 5→15. Use this order where contacts share a home. Require
   the moving setting, both ready and tag 4 on each new single. Its
   incoming hand is upper, so every work answer gives the same ray
   after projection. Sum those answers.
3. At 6–15 take a strict contact with both ready. Compare settings
   0 and 1 separately. At each home score $X=1$ on phase tag 0,
   $-1$ on 3 and zero otherwise. Sum both work labels. The table
   entry $Y^s_{k\ell}$ is the conditional mean of $X_6X_{15}$.

For $t=+1$ and setting 0 the two conditional tables are

| Writer at 14 | Both wait | Rear ready | Lead ready | Both ready |
| --- | ---: | ---: | ---: | ---: |
| + | −.040103 | −.038706 | −.050602 | −.048839 |
| − | −.089076 | −.069106 | −.080960 | −.062809 |

## Read the two signed responses before selecting cancellation

At each arrival through 5→15 count the next answer at 15 with **every**
outcome eligible. For the first arrival stop selection before 15→6.
For the second stop before 6–15. Use the same clock cell in each
writer comparison. On separate copies read the two neutral face 9
payments at 15 as in [the calibration](RELATIVE.md), giving
$K=\log(r_2/r_1)-3\log(r_1/r_0)=2.5$.

The incident edge on the two visits is $-2s$ and $-2s-t$ respectively.
The extra offset is the first probe's own writing. A real response $z$
has movement cost $(e-z)^2-e^2$ at incoming value $e$. Thus the
difference of costs between writer panels is $8z$ on either visit.
All other contacts on these paths avoid the second circuit's writing.
The price part of a ready filter is scalar and each carried hand keeps
its own reserve across a move. Under the same quadratic work, common
exponential slope and equal sharing assumptions, the two next-ready
rates $p_+,p_-$ give $z=10\log(p_+/p_-)/K$ separately on each visit.

For the lead double and two waits the rates are .851149 and .662875
on the first visit, .369593 and .474567 on the second. Every clock
cell gives $t,-t$. Independently the two bills read
$1+4st,-1-4st$. They sum to zero. The phase comparison below uses
neither bill.

## Why the joint sign is independent of the two phase origins

For each writer, the strict sign takes the product of the two sharp
contrasts into a product of imaginary parts, as in
[the strict detector calculation](../SECOND_PHASE.md). Before that
contact the travelling hands factor. Each port turn preserves the two
blocks, each tag before cancellation reads a different hand, and a
price change affects a successful ready filter by a scalar. Write

$$
Y^s_{k\ell}=A^s_k B^s_\ell,\qquad
A^s_k=a_k\sin(\alpha+\lambda^s_A-k\delta),\qquad
B^s_\ell=b_\ell\sin(\rho+\lambda^s_B-\ell\delta).
$$

Here $\delta=\beta\gamma$ is the common ready advance. The two initial
tag 0 rays each contain one ground and one upper component. A wait
rescales them by positive reals. A ready answer also gives their
upper-to-ground ratio the phase $e^{-i\delta}$. This precedes all turns.
The amplitudes $a_k,b_\ell$ can depend on the respective answer but
are independent of $s$. The offsets $\alpha,\rho$ absorb both local
axes, the turns, the first probe's deposit on the second traversal and
the final exchange. The replay checks the factorization against all
terminal branch probabilities.

Take two determinants using rows in writer order $+,-$. Define
$D_A$ with columns $Y_{00},Y_{10}$ and $D_B$ with columns
$Y_{00},Y_{01}$. Let $P=Y^+_{00}Y^-_{00}$. For
$\Delta_h=\lambda^+_h-\lambda^-_h$ the comparison is

$$
D_A D_B P =
P^2 a_0 a_1 b_0 b_1
\sin^2\delta\,\sin\Delta_A\,\sin\Delta_B .
$$

Indeed $D_A$ contains the factor $B^+_0 B^-_0$ times the determinant
of the lead sine table, $-a_0a_1\sin\delta\sin\Delta_A$. Interchange
the roles for $D_B$. A zero baseline, a missing phase component or
a collinear clock gives an inconclusive test.

On 5→15 the upper relative to the triplet receives phase $-e\theta$,
with $\theta=5/18$ from [the link comparison](../WORK_PHASE.md).
Both writer changes are $4\theta$. The extra deposit shifts only the
rear offset. The other turns and final strict link can differ with
$t$ and setting. No alignment of their phase origins is assumed.

| Lead sign | Strict setting | $D_A$ | $D_B$ | $P$ | $D_A D_B P$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| + | 0 | −.001261 | −.000676 | .003572 | $3.05\,10^{-9}$ |
| + | 1 | .001169 | −.001780 | −.003420 | $7.12\,10^{-9}$ |
| − | 0 | −.000869 | −.000232 | .000711 | $1.44\,10^{-10}$ |
| − | 1 | .0000439 | −.000116 | −.000178 | $9.03\,10^{-13}$ |

## Controls, resolution and scope

* Conjugate just the negative probe's writer factor on 5→15 while
  retaining the first deposit, both prices, turns, ticks and strict
  instrument. The product changes sign in all four panels. Removing
  the writer factor from both hands makes both determinants vanish.
  These are changed-response controls. The block phases commute up
  to the strict input, so the replay applies the corrections there.
* Pool tags 0 and 3 at each receiver. Both work labels and all
  remaining terminal labels then have the same conditional distribution
  across writers and controls at fixed $t,k,\ell$ and setting.
* If each contrast has absolute error at most .0002, the two
  determinant signs and the sign of $P$ survive in every native and
  conjugated panel. The replay bounds each determinant error by
  $4\epsilon\max|Y|+2\epsilon^2$. This is a precision requirement.
  The selected words have probability $7.75\,10^{-36}$ to
  $5.31\,10^{-35}$ per prepared opening. These are calculated
  probabilities. No sample resolution is claimed.

The calculation sums the legal orders of the local lists. At each
step divide each eligible setting's lottery count by the count touching
any home with a remaining entry. Other questions cannot alter a future
hand, reserve or edge on those lists. The two signs remain until the
terminal repair. As a cross-check the native comparator replays the
full terminal distribution in both-wait cells.

**2b · Limit of the inference.** Conjugating one sign's entire complex
description reverses both its tick and its link angle. Their relative
orientation survives. An interpretation with opposite writer angles
and oppositely oriented clocks fits the same records. The test excludes
opposite writer phases **relative to a common oriented clock** on these
histories. The measured phase is between two blocks of the hand.
It need not be an electromagnetic charge phase. These comparisons
add to OW-01, 08 and 20. They establish neither an absolute charge
unit nor a magnetic moment, a spatial force or outgoing radiation.

From the repository root run
~~~sh
python -B -m model.candidate_laws.duet.openwave.radar.pair_phase
~~~
