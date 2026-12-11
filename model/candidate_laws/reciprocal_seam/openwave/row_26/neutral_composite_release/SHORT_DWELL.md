# What the first two pickups predict

The eight occupied owners prepare the accepted zero-winding singlet from row 14. The adjoining vacant owners **1557806851** and **1557806848** book their respective gates and report whether they receive a stock. Call their probabilities $P_L$ and $P_R$. The ten owners can also pool their load bits, average the eight occupied address indices and subtract the launch value 4.5. Call this centred reading $X$. The source writes a uniform signed winding $f$ in charge thirds. Dwell $t$ is exchange action on the common commissioned exposure, calibrated by the neutral dimer at 1557806862 and 1557806863. The path index specifies an ordered material register. A physical distance per index would require a ranging measurement. [Preparation and hand](../../row_14/neutral_singlet_profile/README.md) · [Gate addresses](../../row_02/charged_recoil_grating/closed-enrollment.json)

For any of these three diagonal readers $D$, write its mean as $c_2t^2+c_4t^4+O(t^6)$. All odd orders vanish because the prepared line, generator and reader are real in the dressed-word basis. Also $D\psi=0$ at launch. Expanding the unitary gives

$$
c_2=\langle H\psi,D H\psi\rangle,\qquad
c_4=\tfrac14\langle H^2\psi,D H^2\psi\rangle
-\tfrac13\langle H\psi,D H^3\psi\rangle .
$$

Only a single boundary exchange can occupy a pickup at first order in amplitude. It maps each interior word to a distinct exterior word with amplitude $-1/2$. Thus each pickup has $c_2=1/4$ for every winding. The two changes in the centred reading are opposite, each of magnitude $1/8$, giving $c_2(X)=0$.

## A pickup forecast from Bernhard's six-owner cut

For the commissioned electric dwell $F^2/18$, remove the constant quadratic in $f$ from $H_f$, leaving $H_0+fV$ with $V=\sum_j F_j/9$ on the nine active edges. A term of order $f^2t^4$ contributing to an end pickup has two insertions of $V$ and two exchanges. The two exchanges have to cross the *same* pickup gate, one on the ket and one on the bra. If $a,b$ are the values of $V$ on the two words, the two terms in $c_4$ give $(a+b)^2/4-(a^2+ab+b^2)/3=-(a-b)^2/12$, times the squared exchange amplitude $1/4$. Distinct initial words have orthogonal destinations. The dressed swap changes precisely one prefix flux, so $(a-b)^2=q_{\rm end}^2/81$, where $q_{\rm end}$ is the transferred stock's charge in thirds. All higher powers of $f$ in $c_4$ vanish by the same two-exchange requirement. For either pickup,

$$
\frac{c_4(f)+c_4(-f)}2-c_4(0)
=-\frac{f^2}{3888}\langle q_{\rm end}^2\rangle .
$$

In this inventory $q^2=3-2q$. Reflection fixes the mean charges of the two ends to the same value because the accepted singlet line is simple and its generator respects reflection. Neutrality therefore gives $\langle q_{\rm end}^2\rangle=3+3\langle Q_6/e\rangle$, where the six interior owners read $Q_6$ by their two signed boundary fluxes. Their joint 99% interval $[-0.525447,-0.519663]\,e$ predicts a winding-even *decrease* in each pickup's quartic coefficient of $0.000366167$ to $0.000370631$ per $f^2$, rounded outward. The independent ten-owner word calculation gives $0.000368421$. For dwell expressed in bookings with the same proportional exposure, the dimer interval of 0.998043 to 1.003197 exchange actions per booking widens the predicted decrease to **0.000363309 to 0.000375393** because the coefficient scales with the fourth power of the conversion. These coefficients apply near zero dwell. The full propagation supplies the readings at finite dwell. [Cut and hand counts](../../row_14/neutral_singlet_profile/readings.json) · [Independent coefficients](early-release.json)

## Signed drift and its certificate

Reflection reverses $X$ and $f$, so the signed $c_4(X)$ is linear in $f$. At $f=+1$ its value is **between 0.0074 and 0.0076** in mean index per fourth power of exchange action. The certificate builds the exchange matrices on the 2,520 initial words and the 7,560 and 15,120 words reachable within one and two exchanges. Transposition of the second matrix gives the whole part of $H^3\psi$ that can overlap $D H\psi$. An integer vector $z$ lies in the exact colour-singlet embedding. The integer inertia at the filter cutoff gives one eigenvalue below two and no eigenvalue at two. For a rational energy $E<2$, the normalized residual $\epsilon=\|(H_{\rm filter}-E)z\|/\|z\|$ bounds the sine of the angle to the accepted line by $\epsilon/(2-E)$. Integer arithmetic evaluates $c_4$ on $z$. The error bound is $2\epsilon(2\|H\|)^4/[24(2-E)]$, since $\|X\|\le1$. On this path the nine exchange terms have norm at most one each, at most four load contrasts cost eight apiece and each bare prefix flux has magnitude at most six. For $f=+1$ these give $\|H\|\le9+32+9(6+1)^2/18$. [Certificate and changed-action controls](early_release.py)

## Boundary and action checks

Each of the nine booked contacts contributes its exchange, $8(n_j-n_{j+1})^2$ and its electric work. The eight filled owners suppress the load term during the seven-edge filter. Opening the two release gates introduces two vacancy contacts and allows their load costs to change. The tenth, closing gate and the exits to other owners are parked throughout the release. A held offset of electric work on such a gate is a common phase because no stock crosses it. Energizing the closing *load* term would change the experiment. Booking that term alone in addition to the nine complete contacts raises $c_4(X)$ from 0.007487 to 0.014744 at $f=+1$. The controller holds the source and boundary during the release. The released owners measure no controller recoil in this protocol. [Booked material action](../../row_02/charged_recoil_grating/measure.py) · [Boundary control](early-release.json)

The filter and primary release share the row-14 supplied relative dwell. The single c4 field-action rate of the specification gives $F^2/36$ per unit with $\kappa=18$. Applying that rate during release on the *same* filtered preparation gives $c_4(X)=0.003752$ at $f=+1$. The winding-even pickup coefficient scales by one quarter because it contains two electric insertions. Turning electric work off gives zero signed coefficient. Adding a separately declared common load ramp of one exchange unit per occupied index gives signed coefficients $-0.081418$ and $-0.096391$ at windings $+1,-1$. The reader distinguishes that introduced common drift from the signed electrical response. The relative electric dwell and the eight-stock selection are apparatus settings. [Construction c4](../../../SPEC.md#declared-construction) · [Both ring rates](../../row_02/charged_recoil_grating/README.md) · [Release coefficients](early-release.json)
