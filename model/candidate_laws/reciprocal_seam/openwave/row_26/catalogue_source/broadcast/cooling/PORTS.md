# Four signed kicks from the two stock orders

The two partners can use one colour hand to choose the sign of an odd circulation and later send a pulse only on a flip. The order is restored after each kick. **The hand replaces the original lower.** This is a commissioned preparation on the catalogue chart. The helpers, neighbouring slots and addresses are checked against the release. The prepared stocks and coherent gates are supplied.

[Native replay](ports.py) · [Address and pulse receipt](ports.json) · [Independent checks](test_ports.py) · [Oscillator calculation](energy.py) · [Earlier routings](../readings.json)

## A charge reference held fixed in both arms

Keep the upper at A. At B replace the lower of charge $-3$ by a colour of charge $+1$. Charges are in thirds. Keep the [helper](../STOCK.md) at F. Let O be B's third neighbour, distinct from A and F. Give O a lower, and each of its three neighbours a colour, including B. Other source stocks have zero charge. Use weak uppers for neutral spectators, leaving the second helper vacant.

| Faces | A | B | F | O | Other two colour owners |
|---|---:|---:|---:|---:|---|
| [38077–38078](https://ldc.floatingpragma.ai/catalogue.html#pairs/live/38077-38078/0) | 1360103518 | 1360103513 | 1360103515 | 1360104230 | 1360104231, 1360104236 |
| [77348–77458](https://ldc.floatingpragma.ai/catalogue.html#pairs/live/77348-77458/0) | 1360241572 | 1360241575 | 1360241573 | 1360241574 | 1360241241, 1360241580 |

The owners set the signed reference $E_\parallel(a,b)=\phi_a-\phi_b$ with $\phi_O=-1$ and all other entries zero. Its outward sums are the new charges. Its circulation around any closed face is zero by telescoping. With zero magnetic reference it stays fixed under c2 and contributes $3/(2\kappa)$ to the field account. Its inner product with every circulation vanishes. Use the same preparation in the blank and occupied comparisons. The pure odd input is prepared separately at the [catalogue energy](../../README.md). No additional odd projection comes from changing these stocks.

On the first source the earlier exterior seam from 1360104230 to 1360104236 now has reference $-1$. On the second the corresponding reference is zero. Subtract these local references before comparing electric squares. O and the other two colours on the first source receive no gate. On the second, any borrowed spectators on a route are restored. The [pilot, meter and both receivers with all their partners](../../../../row_27/catalogue_link/broadcast/readings.json) occupy twenty separate addresses per case. None intersects the star or source operations. Each neutral instrument can add a fixed gradient giving its own charges by solving the graph Laplacian on the connected component. Its cross term with the source gradient is $\phi_O$ times its charge at O, hence zero. The instruments' reference must also be matched.

## Prepare the hand and select its axes

Use local primitive ports at B. These exposures use the [twelve-port cell generators](../../../../../coupled/make_tables.py). The [antipodal pulse](../../../vacuum_release/retarded/clock_pair/meter/NOTE.md#local-pulses-and-unconditional-transfer) $D_p(s)$ acts as $\exp[is(I-pp^T)]$ on the three colours and $e^{-is}I$ on **both** weak levels. The second factor matters when the colour leaves B. Seal each antipodal word with no intermediate read, exchange or field advance. The net action preserves charge. The construction assumes calibrated signed exposures, including angles outside the fixed $\pi/6$ trials.

Take $u,j,v$ from ports 0, 1, 11 with antipodes 3, 2, 8. Red is $u$. Blue is the normalized component of $j$ perpendicular to $u$. Within their plane, $X$ has eigenvalues $+1,-1$ in that order. Set

$$
 \sin^2(t/2)=25/32,\quad 0<t<\pi,\qquad
 Y=D_j(t) X D_j(t)^\dagger,\qquad
 Z=-iXY,\qquad R=D_u(\pi/2)D_j(t).
$$

Since $|u^Tj|^2=1/5$, the red return amplitude through $D_j(t)$ is $(1+4e^{it})/5$ with squared modulus $1/2$. Thus $Y$ anticommutes with $X$. The quarter turn gives $RXR^\dagger=Z$. In the ordered basis $|Z+\rangle,X|Z+\rangle$ these axes are exactly $\sigma_x,\sigma_y,\sigma_z$ in [the timed comparison](test_energy.py).

One can start with a sharp third colour $e_3$. The first and last axes $u,v$ lie in its coordinate plane. Write $c=v^Tu=1/\sqrt5$, $b=u^Te_3=v^Te_3$, $w=(u-cv)/\sqrt{1-c^2}$. Choose $s$ between zero and $\pi$ with $|b[c+(1-c)e^{is}]|=c$. Then $d=D_u(s)e_3$ has $v^Td=c\eta$ for a unit phase $\eta$. Set $e^{is'}=\eta\sqrt{1-c^2}/(w^Td)$. The pulse $D_v(s')$ sends $d$ to $\eta u$. The replay gives $s=2.05276614$, $s'=1.43409976$ radians. Apply $R$ for the initial $Z=+1$.

## The relative phase of the order matters

Let $S$ be the full dressed exchange of A and B. A colour moving from B to A gives one positive unit on the seam read at A. The reverse shift is negative. Write $H=\exp[-i\pi(I-S)/4]$ and $D=D_u(\pi)$ applied at B. Select the order by **first** applying $D$, then $H$, then $D$, then $H$. With home meaning colour at B, the matrix of $D$ in home and swapped order is $\operatorname{diag}(1,-1)$ on red and $-I$ on blue. Thus

$$
 E=HDHD=\begin{cases}
 -iI &\text{on red},\\
 S &\text{on blue}.
 \end{cases}
$$

Indeed the red sign conjugates $S$ to $-S$, while on blue $H^2=S$. The $-i$ comes from the common phase of the two half exchanges. Use $E^\dagger$ after the circulation, with inverse half exchanges realized at exposure $3\pi/2$. Applying $E$ twice would instead leave a relative minus sign. Dropping the upper's phase interchanges the selected orders. The [tests](test_ports.py) detect both errors.

For each odd kick take the [28 full exchanges](../../route.py) in reverse for the positive orientation. The forward route writes $(q_A-q_B)C(1,-1)$. Thus the reversed route gives $+C(1,-1)$ at home, $-C(1,-1)$ when swapped. Undo the selector. The direct link writes and both material phases cancel because the field is parked during the gate. This realizes the $X$ kick. For $Y$, apply $D_j(t)^\dagger$ before this word and $D_j(t)$ afterwards. Reverse the route for the opposite kick. Between kicks leave the colour untouched while c2 advances on the paired records. The order of signs for [the four ages](energy.py) is $+X,-X,-Y,+Y$.

## Read the flip and send the common pulse

Apply $R^\dagger$ and select the order once more. A and B can copy the terminal order. Run the same exchanges in either outcome. Lend B the stock at F by a full exchange, run the **forward** 30-exchange common route or its inverse with equal probability, then undo the loan. On the $Z=+1$ branch A has the upper and B the neutral helper, giving zero current around the faces. On $Z=-1$ A carries the colour and B the helper, giving $\pm C(1,1)$. The loan's own writes cancel. Undo selection and apply $R$. The net amplitudes are the two $Z$ projectors with exactly those displacements. There is no surviving direct write. The order record may be retained. Resetting a flipped hand for another trial would be an additional operation.

The replay tracks all three basis colours, both orders, both signs and every labelled stock through each route. It composes the half exchanges by coefficients of the direct link and loop shifts, checking every coefficient after the inverse. It also verifies the two squared odd norms 14 and 12 and common norms 10 and 12. The formulae above describe ideal exposures. Independent matrix exponentials check the numerical implementation to absolute tolerance $2\times10^{-13}$.

## Replay

Release **20261203-electric-seams-v1**, run **level202-r7904**, manifest SHA-256 **c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac**. The mounted replay verifies the [original stock sample](../STOCK.md#replay) and reads eight rows each from `keys.u64`, `neighbors.u32`, `reverse.u8` and `ports.u8`. The added 208 bytes use the two groups in `STARS`, in that file order. The receipt pins their SHA-256 and checks each reciprocal slot. Run from the repository root.

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.broadcast.cooling
python3 -B -W error -m "$p.ports" --archive
d=$(printf %s "$p" | tr . /)
python3 -B -W error -m pytest -q -o consider_namespace_packages=true "$d/test_ports.py"
~~~

Omit `--archive` to replay from the committed sample.
