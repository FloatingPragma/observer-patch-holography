# Three tracked reversals measure which impulse a guide must carry

**Observer 2027 received both of its releases back from the same fork. A third observer then tested that fork with an independently funded moving reference. The fork reversed all three units on their own incident bonds and returned to its original three job prices and payees.** On the independently paid work ruler, **89.81% of the long target's local reversal impulse is perpendicular to both other recoil lines**. No choice of momentum magnitudes for those two references can absorb that component. This is a balance in units of the target impulse, conditional on the work chords representing the local momentum directions. [Native flights](books.json.gz) · [Paid rulers and fork bids](ruler.json.gz)

### 2a, 2b · The three observers' records

The first grant at 2027 went through 2030, 2025, 2000 and 2007 toward 2004. After that first departure, a second grant let 2027 pay 2004 directly. The fork received the short reference on credit 1 and returned it straight to 2027. On credit 2 it received the long target from 2007 and returned it to 2007. The long target retraced its full route. At 2027 the short reference arrived on credit 1 and the long target on credit 2. The laboratory then tested the guide's third occupied contact. After 2004's second issue, a new grant at 2011 released a third moving unit toward 2004. It returned directly to 2011. This last release was triggered by the fork and can overlap the target's homeward trip. Every funding assignment compatible with the bilateral payment books gives these three identified turns.

| Preparation | What observer 2004 recorded |
| --- | --- |
| Two grants at the launch station | 2027 in and out, then 2007 in and out |
| Long target caught at the first relay | Same first reflection, with no second visit |
| Only the first launch grant | 2007 in, 2027 out; later 2027 in, 2007 out. One and the same unit visits twice. |
| Two launch grants and the moving reference | Original two reflections, then 2011 in and out |
| Same two grants and a local grant at the fork | Original two reflections, then 2011 out before any receipt from 2011 |

Changing only the fork's first payee sent the short reference toward the returning long route. All twelve such controls permit multiple assignments and fail the same-body test for the two reflections. The experiment covered all three choices of the long arm at 2027 and its opposite register 2026, with both native receipt priorities. All twelve three-reference shots passed. Once the two launch grants have been made the original pair runs freely. The third admission and the choice of initial doors are supplied. The reference and the target are distinguished by their separately dated releases and agreed routes. These inputs establish no difference of species. [Funding reconstruction](read.py) · [Earlier one-clock reversal and driver controls](../README.md)

On disposable copies of the three-reference opening and closing cut, zero, one, two and three grants were offered at the fork. Both ends recorded exactly the first zero, one, two and three jobs to 2027, 2007 and 2011 in that order. The readings agreed before and after the three reflections. A model assigning the fork's entire mechanical momentum to a function of these prices and directions gives zero change for the fork. Its local journal nevertheless records six additional events. Momentum stored in other degrees of freedom or transferred to an extended support remains possible.

### A projection independent of the reference momentum calibration

Use Euclidean chords in one stationary inertial reconstruction at the fork. Let the outward unit vectors along the short, long and third reference bonds be $u,t,v$. A body that arrives and leaves on the same bond has impulse $s u$, $h t$ or $r v$ respectively, where each coefficient is the sum of its incoming and outgoing positive momentum magnitudes. This uses collinearity of the two instantaneous momenta with the measured bond. A curved trajectory within the last contact can change this interpretation. The net reaction of the remaining system over these three turns under closed momentum accounting is
$$
J_{\rm rest}=-s u-h t-r v .
$$
Here the three turns can happen successively. The equation accounts for transfers at the fork, requiring other sources of impulse during the enrolled turns to be included in the remaining system. No duration, mass, equal-speed assumption or mechanical gain per payment enters this equation.

The [grounded work survey](../../incoming/common_ruler/README.md) was taken independently at both cuts using a 384-grant source at each of the four endpoints, a blank and a separate three-door commissioning test. All six rotated or opposite-register mountings gave the same corrected Gram matrix of **unnormalized** outward chords:
$$
G=\frac{1}{816}\begin{pmatrix}473&167&176\\167&473&176\\176&176&464\end{pmatrix}.
$$
Every finite-dose entry differed from the calibrated limit by less than 0.00092. The squared fraction of the long chord perpendicular to the two reference chords is its squared residual after orthogonal projection divided by its squared length. Using the Gram determinant this gives
$$
f^2=\frac{\det G}{G_{tt}(G_{uu}G_{vv}-G_{uv}^2)}=\frac{29376}{36421}.
$$
Thus the projection of $J_{\rm rest}$ on the reference-plane normal has magnitude **exactly $f h$**. The two moving reference impulses can have arbitrary sizes. Treating the third paid reference as the entire mechanical recoil of the guide would miss this component. The finite-dose readings alone also give $f^2>0.77$ on every panel. Choosing the third bond as the target instead gives $f^2=459/580$. The argument bounds momentum exchanged with the remaining system in the chosen spatial calibration. Wider apertures or a different physical angle measurement could change that calibration.

### A mass bound and a direction-only calibration

Let $P$ be the elapsed span at 2027 between its first departure and the long target's return in the stationary frame. The two traversals of 2007–2004 by that target lie strictly inside the interval. If the last two legs are inertial coasts of a constant positive rest mass $m$, and their durations are $s_1,s_2$, then $h\ge m\sqrt{G_{tt}}(1/s_1+1/s_2)>4m\sqrt{G_{tt}}/P$ in either Newtonian dynamics or special relativity. An independent upper bound $K$ on the magnitude of the remaining impulse along the measured normal would therefore imply
$$
m<\frac{K P}{4 f\sqrt{G_{tt}}}
=\frac{K P}{2.73505\ldots}
$$
when lengths are in work-ruler units. $P$ is a target-defined clock span, not an independently measured number of seconds. The native records do not yet supply $K$, the constancy of velocity on each last bond, or the conversion from the reconstructed interval to mechanical time.

For ratios there is a weaker calibration than measuring the magnitude of every impulse. An independent bearing of the *total* remaining recoil in the same Euclidean frame determines $s:h:r$. The three unit vectors are linearly independent, so expand the negative of the measured unit recoil direction uniquely in the basis $u,t,v$ and check that all three coefficients are positive. A common unknown magnitude cancels. Independent incoming and outgoing proper speeds on those same coasts then give ratios of constant rest masses by dividing each coefficient by its corresponding sum of proper speeds. A single next-payee bearing at the restored fork, even with its sign freely chosen, cannot supply this recoil direction. Each such bearing lies on one of the three axes and would set two strictly positive coefficients to zero.

Run `python3 -IBS read.py` here for the source assignments and exact momentum projections. Run `python3 -IB acquire.py` in the model environment to repeat the native flights, surveys and calibrated job bids.
