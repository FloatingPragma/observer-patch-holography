# Four receivers distinguish a shared launch phase

After one flight, **any three of the four receivers have exactly the
same joint binary statistics in two preparations**. All four together
predict a difference of $8.30242\times10^{-10}$ in the probability
of four successes. Independent local rotations and a correlated
preparation account for the entire result. A second comparison
distinguishes the two signs of a supplied phase gradient.

[Calculation](measure.py) · [Predictions](receipt.json).
From reverse-engineering-reality run
`python -B -m model.candidate_laws.duet.openwave.phase_control.measure`.
This checks the receipt, interval arithmetic and native branch
probabilities. No frequencies are sampled.

## 2a · Preparation and delivery

On Duet L0 put doubles at the launch homes in chain order and singles
elsewhere. Give every home reserve 3.5, blank edges and every single
hand $e_4$. At launch home $j$, numbered from zero in the list, prepare
$(e_0+z_j e_1)/\sqrt2$ in Duet's score basis. Hide the phase choices.

| Launch chain | Corresponding receivers | Ports |
| --- | --- | --- |
| 10, 11, 12, 13 | 14, 16, 17, 18 | 0, 0, 0, 0 |
| 0, 1, 5 | 4, 2, 15 | 5, 0, 0 |

Run the ordinary lottery. Match trials in which each pair shares
its first question, a setting-0 load comparison. Require no order
between pairs. These proposal conditions have probabilities
.000015089 and .000204572 respectively, independent of all answers.
The calculation sums every order by considering the first question
touching any remaining pair.

Each receiver scores one if the shared comparison delivers the
double and it answers ready on its own **second question**. Score
zero otherwise. Keep every wait, setting on the second question,
work report and tag. Compare scores by launch trial and pair, using
the shared first question to check the match. Each receiver sees its
own delivery. Comparing their lists is supplied, with no assumption
about the duration of exchanging reports. No receiver pair is adjacent.

## Why the comparison works

At fixed phases the success probabilities factor, even if second
questions overlap. Readiness comes before any action, and nothing
changes the new holder before its next question. At delivery the
signed hand arrives intact after its ready filter $K$ at 3.5 and
port turn $U$ through $-\pi/6$. Its price is 3. The work and tag
measure the single sent back, whose probabilities sum to one.

Write $g,b$ for the ready probabilities at price 3 on scores 0,1,
and $s$ for the upper hand's at 3.5. Put $u=(UK)_{00}$ and
$v=(UK)_{01}$. For a phase $z$ the success probability is

$$
\frac{s}{2}\big[b(|K_{00}|^2+|K_{11}|^2)+(g-b)|u+zv|^2\big]
=m+\operatorname{Re}(Az),\qquad A=s(g-b)\bar u v .
$$

The first approvals alone are phase blind. Deleting the port turn
sets $v=0$, killing the signal. Retaining the local turn, filters
and whole-hand transfer suffices.

**Four receivers.** Draw $z,w$ independently and uniformly from
eighth roots of unity. Use $z_j=z w^j$ against independent uniform
$z_j$. Every term involving phases must balance powers of $z$ and
$w$ to survive averaging. No product using one, two or three
distinct receivers can do so. Consequently all corresponding binary
distributions agree. In the fourfold product, $0+3=1+2$ supplies
two conjugate terms. The shared preparation gives $m^4+|A|^4/8$
against $m^4$. Reversing the first phase subtracts the same excess.
The probabilities in that order are .204685817377, .204685816546
and .204685815716.

**Three receivers.** Keep $z$ uniform and fix $w=\exp(\pm i\pi/4)$.
Each individual probability stays fixed. Receivers 4 and 15 both
score one with probability .452752247 for plus and .452789777 for
minus. The difference is $-\operatorname{Im}(\bar A_5 A_0)$, with
subscripts denoting the two ports. Independent phases give .452771012.
In the receipt each mask names the receivers required to score one,
in table order. Sum both outcomes at every omitted receiver.

## 1 and 2b · Scope

With only like signs and singles, load comparisons rotate local
hands and possibly swap them. No strict cancellation occurs.
The signed hands never meet a sharp phase meter. Independent phase
rotations between the triplet and doublet of each signed hand commute
with every filter and turn and travel with that hand. Even joint
histories cannot read such a gradient here. The test uses a phase
**within** the triplet.

The chain order, launch phases and axes are supplied. The records
distinguish a shared phase pattern from independent phases. They
leave a classical random choice of local preparations fully viable.
Neither a dynamically generated collective wave nor a wavelength,
travel speed or massive dispersion follows from this comparison.
