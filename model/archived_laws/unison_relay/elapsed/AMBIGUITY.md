# One phase scan can miss a tenth of a period

**A hand from 3 reaches 5 on its third write. Every first-read
probability is compatible with either three or 2.9 nominal
periods of rotation.** This holds even with every measured port
and link operation fixed. One additional measurement at a
[different final angle](analyser/README.md) separates those
possibilities on the same path.

[Earlier path selection](../RETURN.md) · [Original deliveries](../delivered.npz)
· [Phase controls](../return.npz) · [Interval reader](ambiguity.py)
· [Certificate](ambiguity.json) · [Independent checks](test_ambiguity.py)

## 1 · One previously selected encounter on Relay

In the ordinary, fully settled L0 history 2025012 the hand follows
3 → 8, then 8 → 17 → 12 → 13, then 13 → 14 → 19 → 5. Each
recipient can follow the signed contact changes in slot order.
After a transfer the next operation is the arriving home's next
slot. The 14–19 meeting has even total load. The [law](../law.py)
transfers the hand there too. The trigger computed from the words
shows no earlier read of this hand. At 5 it first fires after the
three contacts with 1, 19 and 15, in that order, with codes
10, 12 and 40. The last contact rotates the hand but has zero
transfer. The detector resets the hand after that read.

This retrospective calculation checks the pins, inventories and
digests of both archives and rebuilds active commitments on the
original and all 32 matching phase and later offer controls.
The six receivers 0, 19, 1, 2, 9 and 18 agree on the record within
each run. The phase controls change the initial relative phase at
3. Their later offer choice acts on write 4. On the first three
writes all words, visits, meters and earlier signs agree. At 5
the four phases give plus, minus, minus, plus. The eight later
choices repeat the same detector draw. They give no independent
probability estimates.

## 2a · What even an ideal phase scan would identify

Measure increments $x_k$ in nominal periods of slow angle
$\omega=\pi/6$ with modular reference $\pi/(6\ln 3)$ per active
origin write. The executable law gives one free turn each write.
Test alternative elapsed rotations in the effective description.
Keep the two frequencies locked with
$\rho=(3+\sqrt5)/2$. The free turn is $D(x)=\exp(-i\omega xG)$,
where $G=P_\perp\oplus\rho I_2$ and $P_\perp$ projects transverse
to the axis of port 1.

Let $M_k$ be the ordered product of contact and link operations on
this hand after the turn on write $k$. The [reader](ambiguity.py)
uses only the chart, contact codes, slot orders and opening offers.
It constructs the prescribed [port projectors](../../chime/ports.py)
at axes 0, 1 and 5, with angles $(lo-hi)/\sqrt{12}$. First links
are the first turns. For later links compute the oriented cyclic
products of those links around the measured rings, take the
traceless anti-Hermitian derivative and apply the [electric kick
and drift](../../unison_loom/connection.py) using earlier gains.
Use directed adjoints on reverse contacts. The interval calculation
interprets delivered binary floats as exact inputs to the ideal
calibration. It does not read simulator matrices. The numerical
tolerance of the implemented detector is checked separately.

Write $U=M_3D(x_3)M_2D(x_2)M_1D(x_1)$. For the odd detector at
5 define $a=U_{00}$ and $b=-i U_{33}$ in zero-based indices.
Equal input weights and the calibrated detector give

$$
 p(\phi)=|a+e^{i\phi}b|^2/4,\qquad
 z=\overline a b=(p_0-p_2)+i(p_3-p_1)
$$

with $p_j=p(j\pi/2)$. A complete scan measures $z$ and the
sum $|a|^2+|b|^2=2(p_0+p_2)$. Here $|b|$ is fixed and nonzero.
Every doublet tick acts by a scalar, so $b=b_0\exp(-i\omega\rho
\sum x_k)$ with constant $b_0$. Equality of $z$ already implies
equality of $|a|$ and of **all** phase probabilities. The entire
scan contributes only two time-dependent real numbers.

### Exact local ambiguity and a finite witness

At $x=(1,1,1)$ the computed contrast is about
$0.60713746+0.29036836i$. Differentiate the ordered product by
inserting $-i\omega G$ immediately after each free turn. The
Jacobian of $(\Re z,\Im z,\sum x_k)$ has determinant between
−0.002517 and −0.002516. By the inverse function theorem one
can vary the total locally at fixed $z$ while all increments
stay positive. Counting parameters alone would not prove this,
since in other preparations the total alone can be identifiable.

There is also a certified alternative with sum **exactly 2.9**.
Each increment lies within $10^{-8}$ of its respective centre

$$
 (0.4293644770587085,\ 1.271464993887715,\ 1.1991705290535766).
$$

Subtract the target $(\Re z(1),\Im z(1),2.9)$, using $z(1)$
for the three unit increments, to form $F$. Take a fixed
nonsingular approximate inverse $L$ of the Jacobian at the centre.
The 160-bit interval calculation bounds $\|I-LF'\|_\infty$ by
0.000041 throughout the box. At the centre $\|LF\|_\infty$
is below $10^{-11}$. Thus $x\mapsto x-LF(x)$ maps the box
strictly inside itself and contracts. Its fixed point gives the
same first-read probabilities as the unit increments. An earlier
reading of the actual words fixes the path in both accounts.
A changed response after reset that depends only on this sign
cannot separate them.

## 2b · Why a determinant alone does not give a clock

If the transport after a tick were allowed to range freely over
$S(U(3)\times U(2))$, a larger ambiguity would hold. With
$\mu=\operatorname{tr}G/5$, replace $x$ by $x+\delta$ and $M$
by $M\exp[i\omega\delta(G-\mu I)]$. The new product differs
only by a common phase. The compensator has unit determinant and

$$
 G-\mu I=H_1+H_{\rm opposite(1)}
   -\frac{1+\rho}{10}\sum_{j=0}^{11} H_j
$$

in the [twelve-port algebra](../../chime/PORTS.md). Projective
probabilities cannot read the common phase. Even fixing the two
block determinants leaves enough freedom for this particular
input family if arbitrary special-unitary rotations in each
block are available. In each block one can send the single shifted
unit vector back to the original and adjust the determinant on
its orthogonal complement. The same map works for every relative
input phase.

That argument concerns uncalibrated transport. The L0 apparatus
uses only three of the twelve axes here and the measured operations
are fixed. The three-write witness above requires no change to
any of them. It is an ambiguity of this detector and timing
interpretation. It does not exhibit a second execution of Relay
or a second spacetime compatible with every observer's clock.
An independent range, elapsed-time relation or second analyser
can supply more information.
