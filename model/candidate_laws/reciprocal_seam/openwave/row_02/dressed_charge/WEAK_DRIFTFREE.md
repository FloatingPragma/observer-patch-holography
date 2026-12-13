# Can the stopped negative stay put without a force?

**Neither stop stays put.** In both [spin launches](WEAK_REST.md), the mean downstream charge increases after the restart with the original field. Even a mixed preparation confined to those four slots cannot keep this mean constant through a time interval. The local energy spectrum suffices to recover the initial inverse inertia. It gives **two different readings** at the same gain.

[Release and exact certificates](weak_driftfree.py) · [Independent integer walks and detector controls](test_weak_driftfree.py) · [Charge and timing apparatus](WEAK_TRANSIT.md)

## What moves when the switches reopen?

Use the same replicas of **20261203-electric-seams-v1/level202-r7904**, booking 79044661257994, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. R 1553752999 keeps its reference. At 34 neutral exchange exposures accept the common flag with U and L at R ports 7 and 6, D at 1553752968 port 1, and L in one of four slots. In order these are Z 1553752996 port 1, A 1553752664 ports 2 and 0, and H 1553752688 port 3. Keep the electric writes coherent. Apply one of the two previously calibrated stops. The supplied preparation can do work.

Resume **all 74 exchanges and the original electric prices**. The two Z–A and A–H contacts have common gain $g$, all others unit gain. There is no applied bias. As in [the corridor](WEAK_CORRIDOR.md), repairs and magnetic advance stay parked. Read the change $Q$ of downstream negative counts summed over these two cuts, from reciprocal fluxes divided by three. Initially $Q=(0,1,1,2)$. During motion include **every** negative crossing, including D. Keep every first success with no subsequent selection by position or spin.

| Stop | $g$ | Initial acceleration predicted from the slot counts | Measured current slope | Increase in $Q$ at .020, millionths | Inertia from passive energy signs |
|---|---:|---:|---:|---:|---:|
| $\pi/6$ | 1 | .0519861–.0519868 | .05075–.05363 | 9.74–11.23 | 2.05354–2.05379 |
| $\pi/4$ | 1 | .0137495–.0137502 | .01228–.01516 | 2.05–3.53 | 2.09461–2.09487 |
| $\pi/6$ | ½ | .0165476–.0165479 | .01586–.01731 | 2.64–4.13 | 4.10699–4.10767 |
| $\pi/4$ | ½ | .0096121–.0096124 | .00885–.01030 | 1.24–2.72 | 4.18913–4.18984 |

Acceleration uses contacts per squared neutral exposure. Inertia uses exposures per squared contact. These are averages on the whole flagged preparation. The [earlier records](weak_rest.json) bound the initial current for every selection of the reference. The new charge and energy banks need no later arrival at T 1553752644.

## Why some spin direction must accelerate

Use $X,Y,Z$ for the Pauli axes within each ordered link, and $P$ for the four slots. Subtract the initial field constant. On the slots the unrestricted generator $H$ and current $J=i[H,Q]$ give
$$
 PHP=\left(\frac{149}{28}+\frac{g-1}{2}\right)I
       -\frac g2 I_2\otimes X+\frac1{28}\operatorname{diag}(6,0,0,5),
 \qquad PJP=\frac g2 I_2\otimes Y .
$$
Each word has twelve unequal exchanges, one with the tested gain. The signed field price changes are $(-13,-19,-19,-14)/28$. Only the two tested swaps change $Q$, so $J$ preserves $P$. The **passive acceleration**, even though $H$ leaves the slots, is exactly
$$
 A=P i[H,J] P=\frac{g^2}{2}I_2\otimes Z+
           \frac g{56}\operatorname{diag}(6,-5)\otimes X .
$$
The independent walk test checks this commutator on the full release. It also checks
$$
 PH(I-P)HP=\frac{11}4 I+\frac{|1\rangle\langle2|+|2\rangle\langle1|}{4}
$$
using zero-based indices. There are eleven external moves from each word, with exactly one shared destination, A port 10. Consequently the energy variance of **every** input on $P$ is at least $5/2$. This bound alone would leave open stationary readings of $Q$.

Take any orthonormal two-column basis for a spin plane in $P$. Write $L,B$ for the two first-arm and two second-arm rows. Zero current and a common positive inverse inertia $g\kappa$ in every reference direction require $L^\dagger B=\kappa I$ by [polarization](WEAK_REST.md#the-stopping-rule). Thus
$$
 L=W\sqrt D,\qquad B=W\sqrt{I-D},\qquad D(I-D)=\kappa^2 I
$$
for a common unitary $W$ and $D=L^\dagger L$. Choose the columns to diagonalize $D$. Its entries either coincide or sum to one. In the complementary case the compressed acceleration has trace $g\kappa/28$. In the scalar case its eigenvalue gap is $11g\kappa/28$. **Vanishing acceleration for every spin direction is impossible.**

There is a sharp floor. Set $z=\sqrt{1-4\kappa^2}$, $a=g^2z/2$, $b=g\kappa/56$. In the complementary case order the weights with the larger first. Write $W^\dagger ZW=n\cdot\sigma$. The compression has scalar part $b$ and squared length of its Pauli vector
$$
 (a+11bn_z)^2+(11b)^2(1-n_z^2)/(4\kappa^2)\ \ge\ (a-11b)^2 .
$$
For equal weights its norm is $|b\pm a|+11b$. Both norms are at least $b+|a-11b|$, decreasing up to $a=11b$ and increasing thereafter. The least possible **largest absolute acceleration** is therefore
$$
 \frac{g\kappa_*}{56},\qquad
 \kappa_*=\left[4+\left(\frac{11}{28g}\right)^2\right]^{-1/2}.
$$
At unit gain the floor is .00876115. Attain it with one column on each link, real positive rows and first-arm probabilities $p=1/2-11\kappa_*/(56g)$ and $1-p$. A single spin direction or a pooled mean can have zero initial acceleration. Indeed each measured plane has both signs in its predicted acceleration spectrum.

## Can any mixture keep the charge stationary?

For each tested gain there is an exact **mean-charge** witness. Let $A_r$ be the four-slot matrix whose expectation gives the $2r$th derivative of $\langle Q\rangle$ at restart. In the calibrated exposure units the following integer weights give
$$
 \sum_{r=1}^k w_r A_r \ >\ 10^{-4}\left(\sum_r|w_r|\right)I .
$$

| $g$ | Weights, starting with the second derivative |
|---|---|
| 1 | 1158, −4226, −4658, −1533, −212, −11 |
| ½ | −23979, 196339, 352025, 201190, 50544, 5389, 224, 3 |

The coefficients were found by numerical search. The proof uses integer arithmetic. Put $K=168(H-5I)$, $V_s=K^sP$ with four input columns. A nontrivial exchange contributes minus 84 times its gain off the diagonal and the opposite on it. If $n$ counts the eight cut changes, $168$ times the field change is $n\cdot(42n+f)$ with $f=(-69,-78,-12,-9,-99,-93,0,0)$ from the [sharp opening](weak_corridor.py). Differentiate the two evolution factors to obtain
$$
 168^{2r}A_r=\sum_{s=0}^{2r}(-1)^{r+s}{2r\choose s}V_s^\top Q V_{2r-s}.
$$
A returning walk of length at most $2k$ never leaves distance $k$. After $s$ steps it stays within $\min(s,2k-s)$ if it can still return. This computes the exact unrestricted answer with 15,572 or 39,898 words. The [certificate](weak_driftfree.py) checks all four leading principal minors after subtracting the stated bound. An independent implementation starts with all 792,540 words and checks each integer matrix modulo 1009.

The mean is analytic in the wait. Constancy on any interval would annihilate every derivative and contradict this inequality. This includes mixed inputs and reference selections. The last order is necessary for this specific test using consecutive derivatives at zero and arbitrary mixtures. Orthogonally project $2I$ away from the earlier even derivatives, first adding $-1$ in both extreme off-diagonal entries at unit gain. The certificate checks exact orthogonality and positive definiteness. Normalizing the trace gives a real mixture, so its odd derivatives vanish too. The witness concerns ideal readings. It does not promise that arbitrary drift is resolvable at finite precision.

## What energy can identify

A common **mean** energy would require scalar compression of $H$. Write $F=W^\dagger\operatorname{diag}(1,0)W$. After subtracting scalar terms the compression times 28 is
$$
 6\sqrt D F\sqrt D+5\sqrt{I-D}(I-F)\sqrt{I-D}.
$$
For complementary unequal weights its off-diagonal is $\kappa F_{12}$. If that vanishes the two diagonals are 6 and 5 times the same strictly positive weight, in some order. For $D=pI$ equality requires $6p=5(1-p)$, hence $p=5/11$. In this case rotate the columns to one per link. The shared exterior destination then gives off-diagonal $\kappa/4$ in the second energy moment. No such spin plane has a common energy distribution.

Yet an energy **distribution** determines the initial response on this preparation. The ten real symmetric matrices $PK^sP$ for $0\le s\le9$ form a basis, by the nonzero determinant of their upper triangles. Replacing the last by $I_2\otimes X$ still gives a nonzero determinant. Thus energy moments through degree nine determine $\kappa=\langle I_2\otimes X\rangle/2$ and the passive acceleration. Two mixtures can have identical moments through degree eight and different $\kappa$. Take opposite small perturbations of $I/4$ along the real symmetric direction orthogonal to the first nine matrices. Its trace vanishes and it overlaps the response. Even the whole spectrum cannot distinguish a packet from its complex conjugate, whose current has opposite sign.

### Reading the spectrum with a clock

Use independent copies and the [held and released arms](WEAK_RESOLVENT.md#two-ends-and-one-phase-standard). Supply a coherent hold with relative phase $12t$ in the same energy convention. For waits 1 through 10 on the neutral clock, the two pointer signs on separate copies measure real and imaginary parts of $\langle e^{-it(H-12)}\rangle$. Keep all outcomes. These are characteristic functions of the energy readings. A common shift of the energy origin can be compensated on the reference arm.

Calibrate these twenty real symmetric operators on ten slot preparations. On calibration copies read the initial slot and use the [routed exchanges and phases](WEAK_REST.md#which-readings-set-the-preparation) to prepare each slot and each equal positive pair. The signs on slots give the four diagonals. Subtract half the sum of two diagonals from their pair reading to recover each off-diagonal. Fit real coefficients to reproduce $I_2\otimes X/2$ on the four slots, using these standards alone. Apply them to the twenty signs of each stopped launch. The coefficient absolute sums are 29.21 or less at unit gain and 40.85 or less at half gain. Losing interference gives zero operators ideally and residual norm $1/2$.

For sign radius $e$ the diagonal errors are at most $e$, the off-diagonal errors at most $2e$. The maximum row sum bounds each operator error by $7e$. Add the fitted operator residual, $7e$ times the coefficient absolute sum and the absolute weighted launch errors. The resulting intervals for $\kappa$ at unit gain are .48690–.48697 and .47735–.47742. They agree with the independent [work, force and velocity readings](WEAK_REST.md#a-held-force-and-two-independent-impulses). Multiply by the calibrated gain and invert for the table. The reader recovers a preparation-dependent response on this instrument. A stationary rest line, free inertia, absolute rest energy and electron identity remain open.

## Reproduction and count resolution

Run `python -B -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.weak_driftfree`. The [earlier slot and clock counts](weak_rest.json) freeze both controls. Seed 79044661258217 gives new aggregate counts with $2^{62}$ simulated attempts per setting. Every triple gives first refusals, minus and plus. The twenty standards groups alternate real and imaginary signs in wait order. Each group holds the four slots then the six pairs in lexicographic order. The same standards are reused for both stops at each gain.

Use the [transit counting and delay bounds](WEAK_TRANSIT.md#replay-and-errors). On each independent signed mean with $n$ successes take $e=2\sqrt{\log(8192/.01)/(2n)}+10^{-10}$. Fewer than 4096 means including calibration give simultaneous counting coverage above 99% conditional on the computed laws. Propagate errors by absolute weights, including through the thirteen archived slot settings for the predicted acceleration and mean energy. Use the archived neutral stay-minus-swap signs to bracket gain by inverse cosine. An error $\delta$ in nominal gain adds at most $\delta(g+\delta+6/56)$ in acceleration and $\delta$ in energy.

The charge pointer has mean $(Q-1)/3$. Differentiate the normalized current measured at $0,h,\ldots,5h$ with $h=.004$ using weights $(-137/60,5,-5,10/3,-5/4,1/5)/h$. Add $30(30h)^5/6$ before multiplying by gain. The generator lies within 15 of 12 at both gains. The short waits use degree 13 about that centre and the Ramsey waits use the [full Chebyshev recurrence](WEAK_POLARIZATION.md#reproduction-and-precision). The numerical allowances and ideal switch and timing assumptions are those of the source calculations. These are simulation-generated records.
