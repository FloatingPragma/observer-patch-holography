# What does one charged lower weigh in the guide?

The observers at **5017, 5019 and 5016** launch one weak lower and ask the 66 owners where it arrives. Six comparisons give mean drift **0.01891559** toward increasing address index. Reversing the splitter reverses the drift. The signed reading fixes an upper band inertia of **$1/24$** per squared pitch at unit gain on the specified guide. Halving the charged exchange gain gives **$1/6$**. A particle with one relativistic rest energy and one limiting speed fails the two faster carrier tests. The guide measures a response of this loaded device.

## Which records enter the measurement?

Use Level 4, seed 2026120113 of `20261203-electric-seams-v1`. The [Level 4 manifest](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261203-electric-seams-v1/observations/level4/manifest.json) has SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The [journal](../../../runs/level4-seed2026120113.npz) has SHA-256 `bcb6e3a640ca2d4214c754f6d02720a0b0754006203deb0b2831d1982c1e9593`. It supplies the enrollment and the sharp vacancy and double comparison at **2661 and 2663**, with the lower at 2663. On replicas prepare the [specified tree](alternating_source.py) with its 30 closed chords, 111 closed exits, parked supports and 66 mobile positions from 2661 to 333. Number those positions from zero. The [detector laws and seeded counts](band_current.py) are calculated for the replicas.

Keep both collar coins and read which entrance owner holds the lower. Each order has probability $1/2$. Exchange if it is at 2663 and hold otherwise. Follow either booking with one free electric step. All mobile labels except the lower at **2661** are neutral uppers. The 32 successive dressed swaps that carry the lower to 5017 each have one free electric step. Then apply the odd exchange phase $-i$ on $(32,33)$, swap that pair, and swap $(33,34)$. Again follow each pulse with the free step. After the splitter the amplitudes at 32 and 33 are proportional to $(1,i)$. The next swap makes each alternative pay one even and one odd electric step. Both finish on even sites. The launch is therefore

$$
\psi=(|32\rangle-i|34\rangle)/\sqrt2
$$

up to a common phase, independent of the staggered field. A splitter with phase $+i$ gives the reversed pulse. The operators include the electric shift on every exchanged link. The corresponding sharp field is part of each ket. Resolving the occupied alternative before release erases the signed drift.

Observer **5019** counts $n$ committed release comparisons, matched to each owner's count. Set $t=n/3$ by the [neutral exchange calibration](ALTERNATING_SOURCE.md#coherence-and-clock-controls). Each owner reads whether it holds the lower at release end. Compare the unique reported index $j$ and score $(j-33)/t$. A displacement by one index is one pitch. Equivalently, sum the changes in right-bank occupancy over the 65 cuts. Neither convention infers a physical length per pitch. Use fresh copies at each duration.

During release commission simultaneous electric and exchange action. Every active mobile load is one, so the load contrast vanishes. The dressed odd projections $J(I-S)/2$ activate every path link, including the end links. Keep the electric energy in thirds squared divided by 36, with no extra linear phase. Each retained link is a bridge. A label exchange restores the unique field of its destination, leaving no transverse record. The two measured electric costs alternate between $394/36$ and $391/36$. Subtract their midpoint and the common exchange scalar $J$ to write the open generator

$$
H=\delta Z-\frac J2\sum_{j=0}^{64}(|j+1\rangle\langle j|+|j\rangle\langle j+1|)
  -\frac J2(P_0+P_{65}),\qquad Z_{jj}=(-1)^j .
$$

Here $P_j$ projects onto an address. The electric readings predict $\delta=1/24$. The drift reader estimates it independently. The changed law halves $J$ in both charged exchange directions during release and keeps the routing, alphabet, charge shifts and neutral clock. The supplied preparation pulses retain their calibrated areas.

## Inferring the sign from one arrival law

Use $M=66$, $q=2\pi l/M-\pi/2$ for $0\le l<M/2$, and $E_q=\sqrt{\delta^2+J^2\sin^2 q}$. For a calculation of the end error alone, replace the end corrections by a closing hopping link. This auxiliary ring has no role in the bookings. In the basis with carrier $\exp(i(\pi/2+q)j)$ on the even and odd sites its generator and directed current are
$H_q=\delta\sigma_z+J\sin q\,\sigma_x$ and $V_q=J\cos q\,\sigma_x$. The pulse has weight $2(1+\sin 2q)/M$ on the even component. Rotate each component with $H_q$ and average its current over $[0,t]$. The terms odd in $q$ cancel. With $\operatorname{sinc} x=\sin(x)/x$ the prediction is

$$
D_t(\delta,J)=\frac{J^2\delta}{M}\sum_q \sin^2(2q)
       \frac{1-\operatorname{sinc}(2E_qt)}{E_q^2}.
$$

In particular the first two derivatives of mean position vanish at release and the third is $J^2\delta$. A [local commutator calculation](test_band_current.py) checks this directly on the open device. The clock uses finite delays.

The inversion at $t=2,J=1$ allows either sign and $|\delta|\le B=1/8$. This bound covers bare cut readings from zero through three thirds, for which a shift by three changes the squared cost by at most $1/4$. The search assumes a uniform alternating potential. Write the last factor times $\delta$ as
$2t^2\delta\int_0^1 u^2\operatorname{sinc}^2(tE_qu)\,du$.
For $x\ge0$, $|\operatorname{sinc}' x|\le x/3$ from the cosine integral. Also $\operatorname{sinc} x\ge 1-x^2/6\ge0$ over the training range. Using $\sum_q\sin^2(2q)=M/4$ and $A=t^2(1+B^2)$ gives

$$
D_t'\ \ge\
\frac{t^2}{2}\left(\frac13-\frac A{15}+\frac{A^2}{252}\right)
-\frac{t^4 B^2}{15}>0.239 .
$$

Thus one signed mean fixes the parameter up to the errors below. At every held time $|D_t'|\le J^2(t^2/6+t^4B^2/15)$ by the same integral. The [independent calculation](test_band_current.py) builds the open matrix from every charge write and evaluates the exponential on the launch.

| Gain | Splitter phase | Records | Open mean | Seeded mean |
|---:|:---:|---:|---:|---:|
| 1 | $-i$ | 6 | 0.01891559 | 0.01902867 |
| 1 | $+i$ | 6 | −0.01891559 | −0.01884398 |
| 1 | $-i$ | 3 | 0.00628758 | 0.00616853 |
| 1 | $-i$ | 12 | 0.03133894 | 0.03146554 |
| 1/2 | $-i$ | 6 | 0.00628100 | 0.00617912 |
| 1/2 | $-i$ | 12 | 0.01883616 | 0.01877088 |

Use $N=2^{26}$ independent accepted copies per row, seed 26612663. The open current $V=i[H,X]$ for $X_{jj}=j$ has norm at most $J$. Integrating that bound on the initial pulse gives $\|(X-33)\psi(t)\|\le1+Jt$. Each score has standard deviation at most $J+1/t$ and centered magnitude at most $65/t$. Bernstein's inequality and a union bound give simultaneous 99% radii
$(J+1/t)\sqrt{2L/N}+130L/(3tN)$, $L=\log(12/0.01)$.
Add the end error below. Invert the first row's interval, rejecting out-of-range readings. This gives **0.040388 to 0.043445** for $\delta$, rounded outward. For each held row use the interval midpoint and propagate the half-width with the derivative bound. All five predictions intersect their measured intervals. Recording the launch alternative or setting the stagger to zero gives zero drift to within the end error. Both alternatives fail the signed test. These uncertainties cover counting under the commissioned instrument. Gains, pulses and clock matching are supplied.

## Can one rest energy explain the currents?

Use separate copies with a real normalized spinor $(a,b)$ multiplied at each site by the carrier above and a common window on 16 cells. The window on $(16+2r,17+2r)$ is $\sqrt{2/17}\sin(\pi(r+1)/17)$ for $0\le r<16$. Set $(a,b)$ along either eigenline of $H_q$ using the unrounded training law. These preparations are supplied. Adjacent dressed rotations can split off the desired magnitude at each site in order from the left. Supply local phases on the lower to set the required arguments, including compensation for the electric steps during setup.

On matched copies read parity $z=\langle Z\rangle$ and the quadratures of $z_d=\sum_j\bar\psi_j\psi_{j+d}$ for $d=1,2$. Group starting indices modulo $d+1$ to make each setting disjoint. A balanced dressed mixer on a pair reads the probability difference for $(\psi_j\pm\psi_{j+d})/\sqrt2$ or $(\psi_j\mp i\psi_{j+d})/\sqrt2$. For a triple, exchange the far pair to bring the two alternatives adjacent and compensate the electric phase. Every untouched outcome scores zero. Sum the signed differences and divide by two. This yields
$z_2=-\rho e^{2iq}$ and $z_1=2ab\,g e^{i(\pi/2+q)}$, with $\rho=\cos(\pi/17)$ and $g=(1+\rho)/2$.
The phase gives $q$ modulo $\pi$. The actual initial current is $J\,\mathrm{Im}\,z_1$. Divide out the measured window overlap only in the hopping terms. The inferred carrier readings on line $s=\pm1$ are

$$
\delta z-J\,\mathrm{Re}\,z_1/g=sE_q,\qquad
v=J\,\mathrm{Im}\,z_1/g=sJ^2\sin q\cos q/E_q .
$$

This finite comparison recovers the local symbol of the period-two interior. The carrier phases are imposed and checked. Translation by two fails at the two ends. On the upper line $dv/dq|_0=J^2/|\delta|$, giving the stated inverse curvature in neutral action times neutral time per pitch squared. The opposite curvature line carries the same negative tag. Removing the window factor does not turn a finite packet into a sharp momentum eigenstate.

| Carrier $q$, line | Centered energy | Carrier velocity | Initial current | Mean drift over 12 records |
|---|---:|---:|---:|---:|
| $1/384,+$ | 0.041748 | 0.062378 | 0.061847 | 0.061783 |
| $\pi/6,+$ | 0.501733 | 0.863034 | 0.855687 | 0.853646 |
| $\pi/3,+$ | 0.867027 | 0.499422 | 0.495170 | 0.495141 |
| $-\pi/6,+$ | 0.501733 | −0.863034 | −0.855687 | −0.857072 |
| $\pi/6,-$ | −0.501733 | −0.863034 | −0.855687 | −0.853646 |

The table gives expected readings at $J=1$. The upper energies for $q=\pi/6$ and $\pi/3$ also occur at $r=11,22$ in the [open standing spectrum](band_edge.py), outside its three fitting lines. Those standing waves have zero net current. Here the traveling carriers test the slopes. At $q=\pi/3$ the upper energy is higher than at $\pi/6$ and the speed is lower. For positive rest energy $R$ and any common speed $c$, a relativistic particle with kinetic energy $K$ obeys $v^2=c^2(1-R^2/(R+K)^2)$, increasing in $K\ge0$. This excludes that identification for these two carrier currents under any common additive energy shift. In particular assigning momentum $\sin q$ to fit the squared energy loses the measured $\cos q$ factor in velocity. The test addresses a single dispersion across these phases. A low-phase effective mass is compatible with the failure at larger phases. A scalar per conserved lower leaves every arrival and current unchanged. Neither a vacuum cost of one electron nor a mass in laboratory units follows.

The two positive carrier comparisons have a separate finite-count test. With the predicted electric calibration and $2^{20}$ independent copies at each of 22 settings, Hoeffding's inequality bounds every signed mean within $\epsilon=\sqrt{2\log(44/0.01)/2^{20}}$ simultaneously with probability at least 99%. Each packet needs one parity, four pair and six triple settings. Each component of $z_1$ has error at most $\epsilon$ and each component of $z_2$ at most $3\epsilon/2$. This gives error below 0.005 in $q$ by the disk angle bound $\arcsin(3\sqrt2\epsilon/(2\rho))/2$. Both true and measured $g$ are at least $1/2$. Since $|z_1|\le1$, the errors in centered energy and carrier speed are bounded by $(2+3\sqrt2+1/8)\epsilon<0.026$. Even intervals of that radius around the reported estimates separate the two energies and the two speeds in opposite orders on this event.

## Propagation and the open ends

To predict the final column, Fourier transform the whole window on each sublattice with normalization $\sqrt{2/M}$. In each mode write $x,y,z$ for the three Pauli means including that mode's weight and $(n_x,0,n_z)=(J\sin q,0,\delta)/E_q$. Put $p=n_x(n_x x+n_z z)$ and $w=2tE_q$. Rotation about this axis gives the time-averaged current

$$
\sum_q J\cos q\left[p+(x-p)\operatorname{sinc} w
                  -n_z y(1-\cos w)/w\right].
$$

Keeping $p$ alone adds the two group velocities with their band populations. For $q=1/384$ only 77.8% lies on the upper line of the comparison ring. The group term gives 0.049230 and the coherent terms add 0.012554. At $\pi/6$ and $\pi/3$ the upper weights exceed 99.7%. All five full forecasts pass the direct open cut test at both gains. The small-phase packet rejects propagation by the group term alone.

Let $d$ count the shortest path from the launch support to either end and $P=P_0+P_{65}$. The comparison ring generator $H_c$ has norm at most $r=\sqrt{J^2+B^2}$ and differs from the open generator by an end-supported operator of norm $J$. Since $PH_c^k\psi=0$ for $k<d$, Taylor's integral remainder gives $\|P e^{-isH_c}\psi\|\le(rs)^d/d!$. Duhamel's formula bounds the norm difference of the two propagated vectors by $Js(rs)^d/(d+1)!$. The current operators differ only by a closing-link current of norm $J/2$ supported on $P$. Thus the difference of the two mean velocities is bounded by

$$
\frac{2J^2t\,b}{(d+1)(d+2)}+\frac{Jb^2}{2(2d+1)},
\qquad b=(rt)^d/d! .
$$

This uses the integral of the directed ring current, avoiding an artificial jump of 65 in the ring coordinate. Through $t=4$ the bound is below $6\cdot10^{-18}$ for the pulse and $6.1\cdot10^{-6}$ for the packets. It covers the end substitution. The printed numerical values use floating point.

~~~sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python -B -m "$pkg.band_current"
python -B -m unittest "$pkg.test_band_current"
~~~
