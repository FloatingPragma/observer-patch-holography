# Two appointments can mistake a phase for a transfer

**2a · A held check.** At World fork 204 the H,Y phase comparison can
infer a feasible redistribution that never happened. Even two local
first-hit checks agree with it. A third check separates the two inputs
at either home. These are [exact simulated predictions](test_early_alias.py)
on the [ten-home station](../../research/holography/common/settled/stationprobe/README.md),
v5 Level 202 job 20261216-v5-r13952-02, shot 0. Keep its supplied stock,
isolation, matched trials, exchange order and readouts.

Use the centre and plus deliveries equally, with DB and AC differences
$d,b$ equally likely on activation and XZ sum $z$ otherwise. Keep both
exposures. In the classical calibration the active probabilities are
$(1/2+u+t,1/2+u-t)$ for loading $u$ and transfer $t$. Fix
$\sigma=\pm1$ and compare to loading alone $u=\sigma/16$, $t=0$.

* **Phase.** Use the [coherent control](blind_wait.md) on the plus
  route. Replace absolute probabilities $7/64$ each of $d,z$ by
  $7/32$ of $(z+i\sigma d)/\sqrt2$. This preserves the diagonal
  weights and earlier inverse-pair histograms.
* **Classical alternative.** Keep $u$ and use $t=7\sigma/16$.
  The active probabilities are $(1,1/8)$ or $(0,7/8)$ respectively.
  Both are legal, including the endpoint. This comparison allows
  the full classical family. A known preparation restriction to
  $|t|\le1/16$ would already reject the inferred setting.

The phase instrument compares one versus three HY launch turns, using
fresh unmonitored copies for each local quadrature and appointment.
Its half-difference is $Z_1=-7/16+u/8$ and
$Z_2=[-7-2u+6t-i(66+4u)]/256$ on the classical family.
**Both** changes therefore give $\Delta Z_1=0$ and
$\Delta Z_2=21\sigma/2048$.

## Why every station-only comparison agrees this early

Write the registered period as UT/BA, CU/TH/BD, CX/HY, XZ/AC.
Bring the first CU before TH, which is disjoint. Only U and T can
supply input to H,Y through the second appointment. Between the two
TH contacts only the second UT can act on these wires after the
first CU. The second CU commutes past TH and can be ignored for a
local report. Other exterior turns act only on discarded inputs.

There is one incoming neutral before TH. Write $a_U,a_T$ for its
amplitudes after that first UT and CU. The [integer replay](test_early_alias.py)
uses $(1-i)I/2+(1+i)S/2$ per exchange, dropping common electric phases.
For either intervention it gives

$$
\Delta\mathbb E\big(|a_U|^2,|a_T|^2,\bar a_U a_T\big)
=\frac{\sigma}{512}(-14,0,7i).
$$

These entries fix the one-neutral block. The vacuum probability is
the complement, with no vacuum coherence because other placements
leave a neutral outside. The same incoming comparison thus suffices
for every history through two appointments with the fixed intervening
contacts, independent station preparation and only local H,Y questions.
No exterior flag or feedback to U,T is available.

## What distinguishes the two

On separate one-turn launches ask H (1600534556) alone or Y
(1600534559) alone about presence at each HY appointment until a hit.
For survival $S(n)$ count all starts, with the miss projection after
each appointment. At one both changes vanish. At two both give
$\Delta S_H=7\sigma/1024$, $\Delta S_Y=21\sigma/8192$.
At three the **phase minus classical** differences are

$$
S_H^{\rm phase}-S_H^{\rm classical}=553\sigma/524288,
\qquad
S_Y^{\rm phase}-S_Y^{\rm classical}=147\sigma/131072.
$$

Either sign survives absolute errors of .0005 per rate. These are
required precisions, without new random counts.

**Price control.** Both alternatives preserve the base mean exchange
price of transport plus exposures, $(12+14u)\pi/4$, excluding encoding
and recovery. In units of $\pi/4$ the first unmonitored station period
changes by $21\sigma/512$ versus $-7\sigma/256$. Even the first BA
turn alone changes by $7\sigma/128$ versus zero. An exterior team
can therefore distinguish the preparations on separately stopped
copies by the [odd comparison](../row_26/ROUTE_PRICE.md) before BA,
with rate difference $7\sigma/256$. BA is disjoint from UT and the
probe. Keep the six other source homes in the vacancy check and
exclude H,Y. The common electric term cancels.

**2b · Limit.** H and Y probe one interacting station. These checks
supply neither two areal radii nor elapsed proper time.

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_27
.venv/bin/python -B -Werror -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_early_alias"
~~~
