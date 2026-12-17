# One charge at H detects a change of the remote source

**2a · Measured on a free release.** H records one bit, whether it holds the positive charge. After the [original two source exposures](../../scatter/ECHO.md), allowing TH to exchange during the release gives H a measurable response. The independently measured [eleventh activation difference](../matter/EQUAL.md) predicts **−1.476 ± .008 charge hits per million launches**. The simulated clock gives **−1.558 ± .477**. No source tag reaches the detector. A separate parity preparation explains why the signal arrives. Six charge-return proportions at H recover three oscillation angles and predict the seventh reading.

**2b · What this establishes.** At fixed positive label, incident field and initial local stock probabilities, two coherent source alternatives select different oscillation spectra. One line speeds up and another slows down. A change in activation probability reweights these spectra. Two preparations with the same mean delivery and exposure action produce distinct H returns. The release detects an interaction. Interpreting it as a change of proper time or as a universal response to energy would require additional comparisons.

[Plan and staged controls](PLAN.md) · [Native simulator and inference](clock.py) · [Counts](receipt.json) · [Independent pulse calculation and exact delivery check](test_clock.py)

## What H asks

Use the [registered v5 opening](../clockpath/README.md) of Holographic World, Level 202 job 20261216-v5-r13952-02, shot 0, fork 204. The [manifest](../../../../../../cloud/receipts/level202-r13952/manifest.json) SHA-256 is
~~~text
e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a
~~~
The [111-home extract](../../returns/sites.json) SHA-256 is
~~~text
1cd50eb7958cbed07ce2a23c147255b22dd42020e21bd3d6f2a5b288e03c1110
~~~
Add 1600534000 to DBACXZUTHYVL = 782,777,730,731,728,776,729,550,556,559,545,722. The opening is archived. The controlled preparations and subsequent returns use simulated copies.

Start the charged clock at H. Isolate T,H,Y with entrance fields $(-2,0)$ on TH,HY. Release with precisely those two exchanges, in registered order 12 then 31, repeated without further control. At H's $n$th HY comparison after release, ask whether H holds charge +1 in the integer convention. Use a fresh bank for each terminal comparison. H gets no launch, pilot or direction tag. Earlier visits are unmarked. The index $n$ identifies a local stop in this experiment. It supplies no elapsed time or intermediate clock record on a single copy. In particular the 54 delivery visits contribute nothing to this axis.

The [isolated HY experiment](../clockpath/README.md) disabled TH during the comparison. Here opening TH couples the probe to the delivered source. We also omit the initial HY splitter and start with a sharp charge at H. The same sharp launch with TH closed is a control. Two sites with one fixed charge and one other label have no spectator order to vary. Three sites suffice for the following test.

## The reference oscillator on three homes

First put a neutral single and a vacancy at the two non-charge positions. For each charge position use the order of the remaining two sites along T,H,Y. Their normalized sum and difference are the **even** and **odd** alternatives. At H these are the two coherent inputs
$$
 (|4,+,0\rangle+\sigma |0,+,4\rangle)/\sqrt2,\qquad \sigma=+1,-1 .
$$
They have identical site probabilities and identical restrictions to either adjacent pair. The launch fields also coincide. The extra information is a relative sign between the outside sites.

The [release rule](../../../../../../SPEC.md#release-and-detection) fixes a six-word sector. An adjacent move of the charge preserves the order of the two other labels. A visit missing the charge interchanges them and hence acts by $\sigma$. The two sectors therefore stay separate. With $k=\pi/4$, $V=\operatorname{diag}(1,4,5)/108$ in T,H,Y order, and $\{i,j,l\}=\{T,H,Y\}$, the exact generators and full turn are
$$
 G^\sigma_{ij}=V+k(|i\rangle-|j\rangle)(\langle i|-\langle j|)
                  +k(1-\sigma)|l\rangle\langle l|,\qquad
 U_\sigma=e^{-iG^\sigma_{HY}}e^{-iG^\sigma_{TH}} .
$$
Indeed the three possible field pairs are $(-1,0),(-2,0),(-2,-1)$. In both sectors the expectation at launch of either individual generator is $k+4/108$. The charge-only detector commutes with spectator interchange. Write
$$
 P_\sigma(n)=|\langle H|U_\sigma^n|H\rangle|^2,\qquad
 C(n)=P_-(n)-P_+(n).
$$
A general input with the charge at H and odd weight $p$ gives $P_+(n)+pC(n)$, including coherent inputs. Two identical neutral spectators give $P_+$ exactly. Either definite neutral-vacancy order gives $(P_++P_-)/2$.

The electric gradient is essential for this particular detector. For $J=\operatorname{diag}(1,-1,1)$, complex conjugation of each mobile block gives
$$
 U_-(V)=-J\,\overline{U_+(-V)}\,J .
$$
Dropping the site-dependent electric term would make the charge probabilities identical at every stop. This is a mathematical control. The registered calculation uses the electric terms throughout.

### How to prepare and independently measure the two sectors

The binary calibration uses **extra pre-launch stock transfers**. A transfer below uses two visits of the isolated link. For a charged transfer require the changed field on the named link before continuing. The receipt includes the success probability and outgoing field of each operation in its direction.

1. Start with the [five stock transfers](../../scatter/path.py), HY, TH, UT, HV, TH. Then exchange V,L and H,V. Move the H neutral along H,T,U,C,X,Z and the Y neutral along Y,H,T,U,C,X. X,Z now each store one neutral. V holds the charge to be launched. Along DBACUTHY the only nonvacancy is the D neutral. The internal fields in that order are $0,0,0,0,-1,-2,0$.
2. On D,B with vacant helper A use the [two empty-helper checks](../../sky/sky.py). Start on D for even, B for odd, by transferring D to B if needed. The two successful columns on DB are $(1,1)/2$ and $i(1,-1)/2$ up to overall phases. Each succeeds with probability $1/2$. On separate copies the 16-visit X analyzer on DBAC reads this parity exactly. One DB exposure has exchange action 0 or $2k$ above the common electric term. It preserves the parity.
3. By fixed complete exchanges move the B mode to Y along the rail, then the D mode to T. These are permutations on a single neutral. Neither rail is read. Finally exchange V,H and require that the charge moved to H. H was empty in both alternatives, so this last herald has the same amplitude and tape for both. It reveals no information about the rail. The full preparation succeeds with probability .499462 to six decimals for either sign and any initial positive colours. Retry only before release, preserving the chosen input.

This binary source carries the activation indicator. A fair D/B distinction can be kept separately. Its encoding differs from the original three-label code below. The measured $2kp$ is the price of the selected DB exposure. Deleting that exposure entirely leaves both parity eigenpreparations unchanged up to phase, so the price incurred on the path is not determined by a terminal frequency.

## Recovering frequencies from H alone

In one sector a unitary on three alternatives gives
$P(n)=\sum_a w_a^2+2\sum_{a<b}w_aw_b\cos(n\theta_{ab})$
with $w_a$ the spectral weights of H. Fold the phase differences into $[0,\pi]$. The frequencies here are radians per completed pair of local contacts. Set $P(0)=1$, extend evenly, and take
$$
 S_j=P(j)-[P(j-1)+P(j+1)]/2 .
$$
These are cosine moments of a positive measure with at most three nonconstant lines, each weighted by $1-\cos\theta$ times its original amplitude. On $f_i=\cos(i\theta)$ for $0\le i\le2$, form
$$
 B_{ij}=\langle f_i f_j\rangle=(S_{i+j}+S_{|i-j|})/2,
 \qquad M_{ij}=\langle f_i f_j\cos\theta\rangle .
$$
Use the same product identity for $M$. Six measured returns suffice. A positive definite $B$ forces exactly three distinct lines. Then the generalized eigenvalues of $(M,B)$ are their three cosines, since the three evaluation columns are invertible.

| Principal line | Even interval | Odd interval |
|---|---:|---:|
| Small | .84392–.84456 | .85509–.85576 |
| Middle | 1.45607–1.45656 | 1.43361–1.43413 |
| Large | 2.30023–2.30087 | 2.28896–2.28963 |

The first two lines exclude a common positive multiplicative rate change preserving the unaliased ordering. These counts alone do not unwrap frequencies modulo a full turn. The three-line bound follows from the verified sector. The full six-word generator is the same in both preparations. Changing a generic nonzero lottery over the two sectors changes spectral weights only.

**Held return.** Set $t_i=\langle f_i f_3\rangle$. On three atoms $f_3$ is in the span of the other three functions. Thus $t^tB^{-1}t=(S_0+S_6)/2$ gives
$$
 P(7)=2P(6)-P(5)-4t^tB^{-1}t+2S_0 .
$$
The predictions are .08463455 ± .00001883 and .06125685 ± .00001994. Fresh terminal banks give .08463384 and .06125571, each within .00000025 sampling error.

For common probability error $e$, each moment has error at most $2e$, each matrix spectral error at most $6e$ and $t$ error at most $a=2\sqrt3e$. Put $l=\lambda_{\min}(\widehat B)-6e>.011$. The Rayleigh quotients differ by at most $12e/l$ since the true quotient lies in $[-1,1]$. For $y=\widehat B^{-1}\widehat t$, expand the true quadratic at $y$. Its error is bounded by
$2a|y|+6e|y|^2+(a+6e|y|)^2/l$.
Multiply by four and add $7e$ for the held forecast.

## Transferring the same signed activation

Use the first largest calibrated $|C|$ over stops 1 through 128, at 110. The two calibration frequencies are .31195061 and .93318079. Closing TH gives .00003700 on both inputs. Marking the rail before release gives .62256570 and .62256567. The conjugate relative phases $+i,-i$ also have equal odd weight and identical entire H records in these terminal experiments.

**Original delivery.** Restore the [original stock](../clockpath/probe.py), including the neutral at Y. No extra VL exchange or binary re-encoding. Prepare D, B or blank in the [centre delivery](../../scatter/radii.py) and apply the two complementary exposures. Freeze the seven source exchanges and retain their electric terms. On the arriving columns the T amplitudes are $(i,-1,0)/(2\sqrt2)$ up to a common phase. The [integer test](test_clock.py) checks these amplitudes and the action ledger. When T is occupied the two spectators are identical. When it is vacant their order is sharp. The outside records are orthogonal between the two cases. No intermediate occupancy measurement is needed. The active labels separately give T occupation $1/8$ and the blank gives zero. Hence for a classical activation fraction $p$
$$
 P_{\rm orig}(n)=\frac{P_+(n)+P_-(n)}2-\frac{p}{16} C(n).
$$
This prediction is checked on the invariant part of the full 360-word sector. The parity calibration instead has slope $C(n)$. The sign of the response changes with the delivery despite the same sign of the selected price change.

For both readers use the [central pilot at common gain](../matter/EQUAL.md) and $\epsilon=\pm1/36$. Keep all score failures and blanks. On the clock bank draw the activation from the native paired probabilities, including the reference and retention. The detector receives only charge hits. The forecast multiplies the **independently counted** positive-minus-negative incidence by the calibrated slope. The table gives differences per million.

| Input | Binary forecast | Binary held | Original forecast | Original held |
|---|---:|---:|---:|---:|
| Sharp rest | 17.199 ± .052 | 17.145 ± .478 | −1.075 ± .004 | −1.062 ± .478 |
| Sharp eleventh | 23.610 ± .108 | 23.627 ± .478 | −1.476 ± .008 | −1.558 ± .478 |
| Independent fair rest | .006 ± .052 | .081 ± .478 | −.0004 ± .0033 | −.032 ± .478 |

**An exact entropy transfer on these reports.** For the sender's public D/B/blank alphabet the entropy in bits is $H_2(p)+p$. The two activation senses satisfy $p_++p_-=1$ exactly. Thus, for the original classical delivery at every stop,
$$
 \Delta P_{\rm orig}(n)=-\frac{C(n)}{16}\Delta S_{\rm mark}
 =-\frac{C(n)}{32k}\Delta W_{\rm selected}.
$$
Here $\Delta$ takes the positive controller minus the negative one. The entropy difference uses the cancellation of the binary terms, and the mean selected action is $2kp$. The incidence counts directly estimate this entropy difference under the fair-label and complementary-sign rules. The detector receives only the charge. Its own binary entropy is a different quantity. A record that also discloses the private score, a regional exterior entropy or a fixed-volume proper area needs a separate identification.

These are central pilot offers, before the receiving aperture. Negating a sharp polarization at rest leaves the two-product activation unchanged, so H remains blind to that reversal. The [raw score comparison](../cone/DIPOLE.md) can detect it.

## An equal-action failure control

On the two original active columns, write $X,Y$ for Pauli matrices in D,B order. The pulled-back exchange generator summed over the 54 delivery visits and both exposures, divided by $k$, is $19I+X-Y$. T occupation is $(I-Y)/8$. Both identities follow by integer arithmetic in the independent check, propagating the columns by the neutral swap and adding squared pair differences at each visit.

Use the two mixtures with $\langle X\rangle=\langle Y\rangle=\pm1/2$ and equal D,B populations. A paired move on the two active modes prepares the Y poles from the two sharp starts. One additional phase on the second pair rotates them to X. Choose the two questions fairly on the preparation side. Preserve coherence between the active columns. This changes the preparation from the classical sign test. Both inputs cost $19k$ on the 54+2 ledger and $2k$ on the selected exposures. Initial preparation and later interrogation are outside that ledger.

H returns **.60315225 versus .56432537** at stop 110. Marking the active pole before delivery removes this contrast, giving .58373881 and .58373883. This rules out determining this clock solely by either mean action on that preparation class. It leaves a precise positive transfer for the classical activation on its original support.

**Errors and replay.** Use $N=2^{48}$ launches per count question. These are aggregate binomial simulations, conditional on successful preparation, with no post-launch selection. For the 36 charge proportions $e=\sqrt{32/(2N)}+10^{-12}$ gives simultaneous exception at most $72\exp(-32)$. The three signed incidence inputs add $6\exp(-31)$. For incidence estimate $a$ with error $b$, the forecast error is bounded by $(b+2e|a|)$ times 1 or $1/16$. The bands cover sampling under the specified instrument. They do not cover changes of preparation, coupling, clock interpretation or source registration.

From the repository root run
~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.raytensor.coupled
.venv/bin/python -B -m "$m.clock"
.venv/bin/python -B -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_clock"
~~~
