# Can the moving receiver carry its own clock?

**Three phase readings on the same four stocks predict the entire initial release.** One combination cancels centre motion and slows with a kick by an exact square-root factor. On the radial standing source it also slows towards the centre. But treating it as the proper clock of a common static geometry gives the wrong pull. Its own phase bends as the opening proceeds. The comparison establishes a local rate at release, without establishing a persistent transition in a bound translating band.

[Preparation and free opening](../NOTE.md) · [Standing source and pilot](../../../../../../../../row_27/phase_source/stationary/radiation/standing/NOTE.md) · [Phase moments](rates.py) · [Readings](readings.json) · [Independent checks](test_rates.py) · [Scalar identities in Lean](Standard.lean)

## A phase the stock readers can measure

A makes the same standing preparations. B and D use copies of the neutral receiver at $R$ and $5R/4$ on the horizontal axis of the optical experiment. Keep the same nine placements numbered from 0, the same electric writes and the same two route settings. At a chosen paired record within the stationary region, park the field and release **all** material contacts. The reference for exposure $t$ is the [local exchange hand](../../../../../clock_pair/meter/NOTE.md) with first half transfer at $\pi/2$. This unit differs from the c6 counts of the preceding optical comparison. All results here are calculated ensemble means on the regular chart.

Use fresh copies stopped after different exposures. For each $i=4,5,6$, the neighbours read coherence between placements $i$ and $i+1$. Together these four placements involve only blue–upper advances. Their stock locations can be distinguished without identifying individual blue stocks.

* Use the same five-edge route as in assembly, with four full exchanges, a **half** exchange on the fifth link and the first four undone. This applies $(I+iS_{\rm path})/\sqrt2$ up to common phase, since the four earlier exchanges conjugate the last swap. $S_{\rm path}$ exchanges the two words including their relative electric write. The inverse route restores every intermediate label.
* Give reports of word $i$ weight $+1$, word $i+1$ weight $-1$, all other landings weight zero. This measures $-2\operatorname{Im}Z_i$ with $Z_i$ the overlap between the two field amplitudes in their assembly frames, conjugating the first. The local readers can check the union by accounting for all four charged holdings. The two-word union is invariant under the path exchange, so no other input contributes. There is no division by the surviving two-word probability. For $2\operatorname{Re}Z_i$, compare even and odd exchange on the last link in the same frame, counting only the union and assigning zero elsewhere. Its projector commutes with that parity.
* Write $a_i$ for the positive launch amplitudes. For centre kick $k$ the launch value is $Z_i(0)=a_i a_{i+1}e^{ik/8}$. Read $\omega_i=-\partial_t\arg Z_i(0)$ from the two quadratures, or from the signed count slope divided by $2a_i a_{i+1}$ at rest.

Define $A,B,C$ here as the three rates in order, and take
$$
 \Omega=A+3B-4C.
$$
This is the phase rate of $Z_4 Z_5^3\bar Z_6^4$ with the same minus sign. Every interval advances the centre by $1/8$ pitch. Even a changing common momentum phase therefore cancels. The three diagonal steps in work are $3/2,-1/2,0$. Requiring both their cancellation and zero coefficient sum fixes the primitive integer weights up to sign. This selects the reading before using any field profile or acceleration.

## Exact conversion to motion

Use $w=8\mu$, $\eta=w/(2a_4^2)=0.42942423$, $\gamma=w/(2a_5^2)=0.54117890$ from the independent blank preparation. The same respective amplitudes occur at placements 6 and 7. Let $l,r$ denote the mean one-turn cosines on L and U relative to blank. Put $u=2r$ in the balanced setting and $u=l+r$ in the sensitive setting. Include a diagnostic price $fX$ per centre position, zero in the source experiment. With $z=\cos(k/8)$,
$$
\begin{aligned}
 A &= 3/2+f/8+z[\eta(l+r)-\gamma u],\\
 B &= -1/2+f/8+z(\gamma-\eta)u,\\
 C &= f/8+z(\eta u-2\gamma r).
\end{aligned}
$$
Indeed at the opening the phase rate of placement $n$ is its diagonal price minus $w z/(2a_n^2)$ times the sum of the two incident residual cosines. Only neighbouring prepared placements have a one-exchange matrix element. Unoccupied exits enter later derivatives. Taking successive differences gives the display. This uses the symmetric flux distribution, including the c5 blank, to remove odd sine means.

At rest the readout separates a common price from the material effect. Write $\chi$ for the independent recoil measured on the illuminated copy. From the [full position commutator](../NOTE.md#an-exact-force-discriminator),
$$
\begin{aligned}
 f_{\rm bal}&=4(1/2+B+C),& a_{\rm bal}&=-\chi f_{\rm bal},\\
 f_{\rm sens}&=4(A+B-1),& a_{\rm sens}&=-\chi f_{\rm sens}
                 -\frac{5\mu}{2\gamma}(A-C-3/2).
\end{aligned}
$$
The tests recover both signs of a supplied price. Without it both inferred prices vanish. One can even use just the two compensated rates to predict the acceleration difference on any common illumination,
$$
 a_{\rm sens}-a_{\rm bal}=
 \frac{5\mu}{2(7\eta-2\gamma)}(\Omega_{\rm bal}-\Omega_{\rm sens}).
$$
This follows since the two rates are $12(\gamma-\eta)r$ plus respectively $\eta(l-r)$ and $(2\gamma-6\eta)(l-r)$. Neither the optical reading nor the far-field profile enters this inference. [Lean](Standard.lean) checks the phase reduction and transfer algebra.

| Preparation | $\Omega_{\rm bal}$ | $\Omega_{\rm sens}$ | Predicted acceleration difference | Position result |
|---|---:|---:|---:|---:|
| Radial, 96 | 1.341042009 | 1.341042112 | $-1.33375\,10^{-9}$ | $-1.33375\,10^{-9}$ |
| Radial, 128 | 1.341045503 | 1.341045561 | $-7.54713\,10^{-10}$ | $-7.54713\,10^{-10}$ |
| Odd, 128 | 1.341045320 | 1.341046197 | $-1.12881\,10^{-8}$ | $-1.12881\,10^{-8}$ |
| Reflected odd, 128 | 1.341045681 | 1.341044943 | $+9.49754\,10^{-9}$ | $+9.49754\,10^{-9}$ |

## A speed from the local phase

The exact opening velocity is $v=8\chi\sin(k/8)$. The preceding phase equations give
$$
 \frac{\Omega(k)}{\Omega(0)}=\cos(k/8)
 =\sqrt{1-v^2/c_*^2},\qquad c_*=8\chi,\qquad |k|<4\pi .
$$
On the sensitive radial copy at 96, one kick $k=3$ fixes $c_*=0.07927785$ pitches per material exposure from this rate ratio and velocity. The held kicks $-5,1.5,8$ predict rates $1.08754,1.31754,0.724568$ within $10^{-12}$ of the direct moment calculation. Sine and cosine here come from one step of the same exchange. This kinematic check by itself gives no relativistic mass shell or identification of $c_*$ with light speed.

The [standing spectrum](../../../../../../../../row_27/phase_source/stationary/radiation/standing/NOTE.md#from-the-local-magnetic-excess-to-both-optical-readings) has $D=0.65840434$ and $\kappa=18$. In its stated radial limit both one-turn cosines are $1-D/(2\kappa^2R)+O(R^{-2})$. Both compensated clocks thus give
$$
 N(R)=\Omega(0,R)/\Omega(0,\mathrm{blank})
     =1-D/(2\kappa^2R)+O(R^{-2}).
$$
Test the hypothesis that this is the lapse, that pitches give the radial length to leading order and that the blank speed $8\mu$ converts the lapse slope to acceleration. Weak static fall would give $R^2 a \to -(8\mu)^2D/(2\kappa^2)=-6.38629\,10^{-6}$. The direct limits are zero and $-1.25865\,10^{-5}$. The sensitive magnitude ratio is $5/(256\mu)=1.97085$. At finite ranges, replace the derivative by the signed secant $-(8\mu)^2[N(5R/4)-N(R)]/[1/R-1/(5R/4)]$ for the coefficient. For the sensitive release the estimates at 96 and 128 are $-6.20248\,10^{-6}$ and $-6.24793\,10^{-6}$ against direct values $-1.22918\,10^{-5}$ and $-1.23652\,10^{-5}$. No common change of units can give zero and a nonzero leading acceleration from the same leading lapse and speed.

## How far the clock runs

The nine placements do not form an invariant band. From each there are at least four first exits that no other prepared word reaches in one swap. Each has amplitude magnitude $1/2$. Consequently for **any** normalized input supported on those words the squared norm leaving them is at least $t^2+O(t^3)$ at short exposure. This argument includes arbitrary field amplitudes on the words.

The compensated phase itself also departs from a constant rate. Let $P$ project on the nine words, $J$ on their union with every first landing. The compressions $P H^n P$ through $n=3$ equal those computed with $JHJ$, keeping all diagonal terms. The two intermediate words of a length-three return must be first landings. In the assembly frame each matrix element from column $j$ to row $i$ has phase given by the corresponding cumulative difference of loop turns. Indeed a competing path of at most three hops and the direct chain between these placements use fewer than six links in total unless $|i-j|=3$. No shorter circulation exists. In that last case every hop must have maximal forward displacement. Each vertex has just one forward edge, leaving the same currents even if advances are reordered. The arbitrary-link test checks the reduction through third order.

Apply these compressions to the launch vector and take the mixed products for each quadrature. A residual turn vector $m$ has mean phase factor $\exp(-m^\top\Sigma m/2)$ with $\Sigma$ the two-face phase covariance. Use the [same periodic c5 sum](../../../../../../../../row_27/phase_source/stationary/radiation/flight.py) with an extra neighbour Fourier cosine for its off-diagonal, plus the standing covariance divided by $\kappa^2$. For $Z$ normalized to one at launch the third phase derivative is $-\operatorname{Im}(Z'''-3Z''Z'+2Z'^3)$. Its compensated value on the sensitive blank is **13.86255** and at radial 96 it is **13.86187**. Even allowing a varying visibility, a pure constant beat would give zero.

**Finite exposure.** At radial 96 the receipt includes enclosures for the six signed count means $Y$ per setting at $h=10^{-4}$ and $2h$. At rest $Y$ is odd by conjugation and flux symmetry. The opening spectrum lies in $[0,12]$ by the twelve possible incident bonds and row sums. Subtracting 6 gives a fifth commutator norm at most $12^5$. The cubic expansion of $Y$ therefore has truncation error at most $(12t)^5/120$. For the sensitive 4–5 comparison the calculated centres are $2.09927969054517\times10^{-5}$ and $4.19855901397568\times10^{-5}$, with truncation bounds $2.074\times10^{-17}$ and $6.636\times10^{-16}$. The estimator
$$
 [8Y(h)-Y(2h)]/(12h a_i a_{i+1})
$$
cancels the cubic term. Its individual rate bias is below $8.5\times10^{-12}$, or below $1.8\times10^{-12}$ in the predicted acceleration difference after propagating all six rate errors. These are analytical truncation bounds on exact means. Floating point roundoff and counting uncertainty are separate. No finite counting precision or sustained proper clock is claimed.

A larger dressed band or a different correspondence to range remains untested here. The standing radiation is extended and the angular preparation supplied. The measured transfer therefore supplies neither a compact gravitational mass nor a universal $G$.

From RER run

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.dispersion.translate.mobile.balanced.standard
d=$(printf %s "$p" | tr . /)
python3 -B -W error -m "$p.rates" --verify
python3 -B -W error -m pytest -q -p no:cacheprovider "$d"
file="$PWD/$d/Standard.lean"
(cd Lean && lake env lean -DwarningAsError=true "$file")
~~~
