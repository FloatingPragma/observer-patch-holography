# Can a charged observer record turn as a spatial spinor?

**Thirty charge positions suffice for a two-dimensional response to the slow spatial turns.** A receiver selects that response with probability $1/147$. The ratio of two subsequent counts at the opposite bearing is $(3+\sqrt5)/2$. The [single-stock test](IDENTITY.md) left only commuting turns at fixed negative charge. Here an observer can compare both orders of perpendicular half-turns at fixed charge and read minus with certainty.

This is a calculation with a supplied apparatus. Two realizations use [paired sites](FRAME_DIMERS.md) and [thirty stationary lines](FRAME_ARMS.md) on replicas of `20261203-electric-seams-v1`, Level 4, seed 2026120113. The manifest SHA-256 is `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The first starts at 2661–2663. In the second the two opposite entrances used below are 663 and 2959. The original journal supplies the contacts and strict service readings. These observers compare charges at named addresses at completed pulses, using one matched c4 exposure per comparison on the clock of the receiver. The experiment supplies the correspondence of addresses with directions and coherent control of the routes. A spatial interpretation in free propagation would require those same turns to describe independent direction and motion records.

[Replay](frame_turns.py) · [Integer checks](test_frame_turns.py) · [Registered turns](../../premises/spin_and_exchange/lifts.py)

## How to turn the charge

Use one slot per direction $x$ from the centre of the twelve-port cell towards a seam midpoint. Number the 30 unordered seams in lexicographic order from zero. The directions are unit vectors in the slow port frame, with north at 4 and south at 16. In each slot the mobile site is either vacant or carries the lower single $L$. Inactive slots may have separate stores. The chart acts only on mobile sites. Test the electric sign on a separate copy or record the total without finding the occupied slot.

Use the 120 lifts of the sixty registered port maps. Element $2j$ uses the shortest registered word of map $j$ with lexicographic tie break. Element $2j+1$ uses its negative on the weak code. Detector slot $2j+1$ instead means the inverse of slot $2j$. The stabilizer of north consists of elements $0,112,1,113$ in that power order. Its generator acts as $iZ$ on the weak pair.

Choose $r_x$ as the first element taking north to $x$. To implement $g$ on the mobile site of slot $x$, find the power $p(g,x)$ of the generator given by
$$
r_{gx}^{-1}g r_x.
$$
Apply just this residual chart and route the slot to $gx$. Use two chart rounds with identities for padding. One 112, two 112s or one inverse 113 give powers 1, 2 or 3. Treat each completed chart as a registered operation. There is no charge conservation claim for every intermediate port pulse in a decomposition of a chart. On the paired sites apply both rounds at both sites, exchange within each pair, hold twice, then exchange back. Each alternative pays three even and three odd exposures. On the stationary lines compress to the entrances first, leaving each inactive entrance vacant. At a fixed number of active entrances the chart costs are then common. Both routing tests check the electric phases separately.

The resulting one-position rule is
$$
U_g|x\rangle=(-i)^{p(g,x)}|gx\rangle.
$$
The intervening sections cancel in two successive turns. Thus the group products hold exactly. Changing $r_x$ by a stabilizer on the right conjugates the matrices by a diagonal phase. The central element acts as $-I$. Elements 32 and 86 anticommute. Compare the two orders coherently and recombine the order control. The minus port accepts every input. This comparison alone would also accept the other spinorial response of the cell.

## Select the slow directions and predict a second reading

Average the matrices of the twelve order-five lifts of the spatial $72^\circ$ vertex turns to obtain $A$. These turns have weak trace $(\sqrt5-1)/2$. The class is closed under conjugation and inversion. Thus $A$ is Hermitian and commutes with every turn. Its four eigenvalues and multiplicities are

| Eigenvalue | Multiplicity |
|---|---:|
| $a=-(1+\sqrt5)/4$ | 2 |
| $b=-1/4$ | 8 |
| $c=1/6$ | 18 |
| $d=(\sqrt5-1)/4$ | 2 |

The checks rebuild all products from the exact word matrices. For $X=12A$ they verify $(X^2+6X-36I)(X+3I)(X-2I)=0$ over the Gaussian integers. The projector $P$ at $a$ satisfies
$$
1800P=(X+3I)(X-2I)\big[5X+60I-\sqrt5(3X+24I)\big].
$$
The checks compare both radical coefficients in $P^2=P$, $\operatorname{tr}P=2$, $XP=12aP$ and all 900 squared overlaps. Anticommuting unitary turns rule out a common invariant line in this plane.

For each $s=b,c,d$ prepare a control with weight $1/(1+|s|)$ spread evenly over the twelve turns. Put the remaining weight on the identity for $s<0$ and the central element for $s>0$. Execute the selected operations coherently at matched duration and project the control back onto its input. Count every rejection. The accepted map is
$$
F=\prod_s\frac{A-sI}{1+|s|}=-\frac{\sqrt5}{7}P.
$$
From a sharp $x$ the retained vector is $\sqrt{15}\,P|x\rangle$ up to phase. The acceptance probability is $1/147$. For an additional turn $g$ the receiving charge probabilities are
$$
\Pr(y\mid x,g,\text{accepted})=15|P_{y,gx}|^2=\frac{1+y\cdot gx}{30}.
$$
Their mean direction is $gx/3$. Thus the charge counts transform with the declared slow bearings. The calibration covers the finite cell group.

Prepare north and read south after element 2 once and twice. The probabilities are 0.00636610 and $1/60$. Their ratio is 2.618034. A bare weak two-level system would instead give $\sin^2(144^\circ)/\sin^2(72^\circ)=0.381966$ in an opposite-state test about the same nonparallel vertex. Its bare turn would mix electric signs.

The independent count simulation with seed 50170416 retains $2^{24}$ trials per setting. It records 2449673037 and 2449160608 prior failures and 106813 and 279881 hits. For independent preparations the two conditional frequencies have simultaneous 99% Hoeffding radius $\sqrt{\log(400)/(2\cdot2^{24})}$. Using opposite interval endpoints gives a ratio between 2.3949 and 2.8777. These are ideal simulated frequencies. The large trial costs are part of the prediction.

## Which alternatives survive?

An upper on vacancies gives the conjugate response and identical position probabilities. A double on vacancies has trivial residual character, as does a control that omits the chart. A lower among uppers has relative character $-1$ on the generator. All three of the latter cases retain some events at the selector but give plus in the order comparison. Charge, order and direction must therefore be read together. The test establishes what the controlled rotations of the prepared line can do. Whether a freely moving excitation carries the frame is a separate, falsifiable question. The [open guide](FRAME_DIMERS.md) loses part of it in one comparison.
