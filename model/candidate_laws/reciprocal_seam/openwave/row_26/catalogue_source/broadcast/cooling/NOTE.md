# Can the same signal lose energy and send a pulse?

**Yes, in a finite controlled experiment on both catalogue pairs.** Four timed circulations let the partners reduce the confined energy by more than the mean work of an outgoing pulse. With the same schedule an empty pair gains energy. Reversing the last two circulations heats both occupied pairs. The change of sign is a check on what the timing selects.

[Working ports and stocks](PORTS.md) · [Ball arithmetic](energy.py) · [Readings](readings.json) · [Independent oscillator calculation](test_energy.py) · [Minimum within this class](Cooling.lean) · [Repeated use](limit/NOTE.md) · [Clock and pilot](../../../../row_27/catalogue_link/broadcast/NOTE.md)

## What the partners would record

Use release **20261203-electric-seams-v1**, run **level202-r7904**, manifest SHA-256 **c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac**. Only the opening, chart, contacts and original stock checks come from the archive. The experiment uses simulated copies with the [same projected field energies](../../README.md) and a new material preparation. Put a colour hand at the former lower partner. The [reference star](PORTS.md#a-charge-reference-held-fixed-in-both-arms) balances the charges. Start with either the confined oscillation at uniformly random phase on the radiative c5 ground, or just the ground. This assumes an independently prepared displacement. The sharp opening alone supplies no such ensemble.

The two partners count continuing c6 records, paired to c3 field advances. They park propagation during each local operation. On the first two appointments the colour controls opposite circulations around the difference of the faces. On the last two they change the colour basis and do the same in reverse. Each circulation includes the 28 full stock exchanges on the two faces and separate order selection and restoration. No path record is kept. At the last appointment the partners compare the colour with its initial direction. A flip triggers a circulation around the two faces together, in a fresh fair direction. All outcomes count.

| Faces | Owners | Appointments | Initial excess | Flips per million on blank | Flips per million on occupied |
|---|---|---|---:|---:|---:|
| [38077–38078](https://ldc.floatingpragma.ai/catalogue.html#pairs/live/38077-38078/0) | 1360103518, 1360103513 | 0, 7, 12, 19 | 1/56 | 2.535 | 61.998 |
| [77348–77458](https://ldc.floatingpragma.ai/catalogue.html#pairs/live/77348-77458/0) | 1360241572, 1360241575 | 0, 15, 28, 43 | 1/48 | 0.0533 | 13.741 |

Why should this work? Wait nearly a turn or two before undoing the first circulation. The two large changes almost cancel. The residual is small. The second pair of changes acts at nearly a quarter turn relative to this residual, with a different colour axis. The two ways to create an excitation then nearly cancel in the flipped outcome. The two ways to absorb one reinforce. The timings were selected using the two measured mode frequencies. Retiming the second operation or changing the hand alters the reading.

| Pair beginning | Confined gain | Outgoing work | Sum | Sum on blank | Sum on occupied with final two signs reversed |
|---:|---:|---:|---:|---:|---:|
| 38077 | −0.0000972680 | +0.0000172216 | −0.0000800464 | +0.0000439905 | +0.0211620 |
| 77348 | −0.0000292546 | +0.0000045802 | −0.0000246744 | +0.0000013443 | +0.00381089 |

The first three columns are **occupied means before any blank subtraction**. Units are the field quadratic divided by $2\kappa$. This differs from the [earlier gate](../ledger/NOTE.md), where the odd mode retained its whole prepared excess. The [finite obstruction to exact vacuum return](../quiet/NOTE.md) still applies.

## The exact prediction

Use the [canonical coordinates](../ledger/NOTE.md#include-the-split-and-the-return) $P,Y_f$ for the odd mode, with $[P,Y_f]=iD$, $D=2\kappa\lambda$, $\kappa=18$, $\lambda=7,6$ in table order. Write $c=(P+i\Omega Y_f)/\sqrt{2D\Omega}$, $\Omega^2=\lambda(1-\lambda/36)$. The excitation price in the quadratic is $\Omega$, while the turn per record is $\theta$ with $z=e^{i\theta}=1-\lambda/18+i\Omega/3$. The free step takes $c$ to $\bar z c$. A one-unit difference circulation costs $\lambda/18$ on a blank and translates $c$ by $\alpha=\sqrt{\lambda/(18\Omega)}$ up to orientation.

Use $D(d)=\exp(d c^\dagger-\bar d c)$ for displacement, and $X,Y,Z$ for the calibrated Pauli axes. The hand starts at $Z=+1$. With appointments $0,n,k,k+n$ the two pairs reduce in the rotating frame to $D(a X)$ followed by $D(b Y)$, where
$$
 a=\alpha(1-z^n),\qquad b=-az^k,\qquad b/a=l+it,\qquad u=|a|^2.
$$
The scalar phases of two kicks on the same axis are independent of the hand sign because that sign enters twice. The two relative sines $t$ are 0.999367 and 0.999928. The phase mixture lets us rotate $a$ to the real axis. Write $x=c+c^\dagger$, $p=i(c^\dagger-c)$, $L=t x-l p$. Then $[x,p]=2i$ and the joint operation is
$$
 U=e^{i\sqrt u L Y} e^{-i\sqrt u p X}.
$$
For input energy $H$, $\mu=H/\Omega$, $r=\sqrt{u\mu}$, the characteristic function of any unit quadrature at $2\sqrt{ud}$ is
$$
 F(d)=e^{-2ud} J_0(4r\sqrt d).
$$
This is the product of the c5 Gaussian and the uniform phase average. The second operation sends the hand observable $Z$ to $Z\cos(2\sqrt u L)+X\sin(2\sqrt u L)$ in the Heisenberg comparison. In the $X$ basis the first term connects opposite signs. The equal-sided displacements around the cosine combine with cancelling scalar phases. They give the mean of the two characteristics for $b+a,b-a$. The diagonal term shifts $L$ by $\pm2t\sqrt u$ on the two signs. Thus
$$
 1-2p_{\rm flip}=\tfrac12[F(2+2l)+F(2-2l)]
                  +\sin(4ut)F(1).
$$

The first displacement adds $u$ to the mean number. The second adds $u$ and a cross term from $Y$ times the displaced quadrature $l x+t p$. The first displacement leaves the mean of the symmetrized $Yx$ term zero by radial symmetry. Its $Yp$ term is $-\langle p\sin(2\sqrt u p)\rangle$. Differentiate the characteristic function at $2\sqrt u$ to obtain
$$
 G_{\rm odd}=2\Omega\left[u-t e^{-2u}
     \{u J_0(4r)+r J_1(4r)\}\right], \qquad
 G_{\rm common}=\frac{12-\lambda}{18}\,p_{\rm flip}.
$$
The free rotation preserves the odd quadratic. The common write has zero odd projection. Its fair sign removes the term linear in the background. Reversing the last pair sends $(l,t)$ to $(-l,-t)$.

The local energy can be read independently on copies stopped before or after the sequence. For example, let $R=(Cu_f)^TE$ be the odd electric sum for $u_f=(1,-1)$, with $C$ oriented edge by face. At three successive free stops the second moment contains a constant and the two harmonics at $\pm 2\theta$. The three distinct frequencies determine the constant.
Since $R=P+\lambda Y_f/6$, the constant minus its c5 value equals $(D\lambda/\Omega^2)$ times the excess energy. Use no further kicks on those copies. The receipt predicts these means and checks the hand probabilities. It assumes ideal moments and does not count actual laboratory samples.

### Why four circulations?

Within two successive groups on $X$ then $Y$, using arbitrary waits and signed **unit** difference circulations, fewer than four cannot cool either of these inputs. Let $A,B$ be the two net amplitudes in magnitude. The same calculation for unequal magnitudes gives number gain $A^2+B^2-2ABR$ with
$$
 R=t e^{-2A^2}\left[J_0(4A\sqrt\mu)
            +\frac{\sqrt\mu}{A}J_1(4A\sqrt\mu)\right]
$$
for $A>0$. With one group absent there is no cooling. The angular integral gives $|J_0(w)|\le1$ and $|J_1(w)|\le |w|/2$ by $|\sin s|\le|s|$ and the mean squared direction cosine. Here $\mu<1/100$, hence $(1+2A^2)R\le51/50$. [Lean](Cooling.lean) proves from this inequality that cooling requires $0<A<1/10$ and $0<B<21/100$. A single kick has magnitude $\alpha>3/10$ on either pair. Each group therefore needs at least two kicks. This minimum concerns circulation count in the stated class. The waits and the number of exchanges used to implement one circulation have no minimality claim.

## Compare the same source with a clock and pilot

On fresh copies independently reverse a pilot at the final circulation. Use the [disjoint meter and receivers](../../../../row_27/catalogue_link/broadcast/NOTE.md) with the same contacts, timings relative to the pulse and terminal readouts. The odd mode stays confined throughout and the new common amplitude is one third of the previous one. The pulse sign is independent and no other radiative mode was driven before this appointment.
The exterior squared electric differences after one paired count are $2.1285\cdot10^{-7}$ and $3.6698\cdot10^{-7}$ after subtracting the matched longitudinal reference. The new meter amplitudes at count two are $s=2/39,40/513$. The change in the cosine hand divided by blank visibility is $-2\Delta p_{\rm flip}\sin^2(s/12)$. At count three the two receivers see opposite transverse changes. Use the same three-count filter with mixing angle $\pi/2$.

| Meter | Hand change in picoradians | First receiver | Display turn in picoradians | Delay in trillionths of a paired count |
|---|---:|---:|---:|---:|
| 38086 | −511 to −508 | 1360103528 | +35.41 to +35.61 | +22.02 to +22.14 |
| 77347 | −271 to −270 | 1360241596 | −2.14 to −2.12 | +0.905 to +0.909 |

The intervals use the local spectral bounds, with no uncertainty assigned to the supplied settings. Changing the mixer to $3\pi/2$ reverses the signs of the turn and short delay at the same source work and hand change. The pilot's first arrival stays fixed. With the return disabled the passive pilot phase stays fixed. The common source thus predicts a real clock and signal comparison on the instrument. It has yet to select a gravitational geometry.

## Resolution and scope

The [calculation](energy.py) uses 192-bit ball arithmetic. The long decimal strings enclose the calculated values within $10^{-21}$ in absolute units, conditional on the exact inputs. The [independent tests](test_energy.py) apply all four timed translations in the laboratory frame with 24 and 40 oscillator levels. They also check the contacts and rational one-step response.

For ideal independent terminal readings let $d$ be one quarter of the flip probability difference and $p$ the larger probability. At $N=2^{29}$ copies per arm the chance either frequency misses by $d$ or more is at most $4\exp[-Nd^2/(2p+2d/3)]<10^{-6}$ by Bernstein's inequality.
This estimates resolving power for the colour flip only. The exterior phase, delay and turn are predictions at much smaller scales.

With additive endpoint conservation the net negative field gain requires the remaining accounts together to gain the difference. A driven apparatus could take up energy on one operation and supply it on another. This test does not price the controls, prove an autonomous source or give a mass. The [repeated-use limit](limit/NOTE.md) relates the accumulated count to the initial energy even for a wider class of inputs. Its rate per free record tends to zero.

Run from RER with the model test dependencies and the adjoining Collider. The mounted and full options check the bounded archive sample and the Collider replay. Omit those two options for the committed inputs.

~~~sh
export PYTHONPATH="$PWD/../large-defect-collider:$PWD"
p=model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.broadcast.cooling
d=$(printf %s "$p" | tr . /)
python3 -B -W error -m "$p.ports" --archive
python3 -B -W error -m "$p.energy" --full --verify
python3 -B -W error -m "$p.limit.bounds" --verify
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$d"
file="$PWD/$d/Cooling.lean"
(cd Lean && lake env lean -DwarningAsError=true "$file")
~~~
