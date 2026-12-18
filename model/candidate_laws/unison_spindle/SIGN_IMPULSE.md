# Can a hand's sign predict an electric impulse?

**The recorded signs give no resolved kick.** Across 8,177
carried hands the signed impulse lies 0.535 standard deviations
below zero under the native detector model. A coupled hand
would give a positive mean in this test. Even a unit transfer
gain at the primitive action shifts that mean by only 0.673
native standard deviations. This gives a reason to consider a
[controlled pulse measurement](PULSE_CLOCK.md).
The [noise test](IMPULSE_NOISE.md) instead pairs two electric
readings and covers the complete active histories.

[Reader](sign_impulse.py) · [Checks](test_sign_impulse.py)
· [Algebra](SignImpulse.lean)

## 2a · What the receivers compare

Use all eight [Spindle settlements](manifest.json), LF SHA-256
`ef85f323a14f79bf09aba688bdedbb84afb9e25c174f05976971be1a47210767`.
Observers 0 and 79 on L1 or 0 and 319 on L2 check the same
delivered packets. Count each sign once. Use the ordered
contacts, opening differences and trigger mask to compute
each hand's [path](feedback.py) and [ordinary sign
forecast](clock.py) before using its outcome. Keep exposures
ending after at least one exchange in their last write,
through active write 52 or the earlier stop. A single hand
can cross several links. Pool histories externally.

For hand $i$ let $T_i$ be the signed sum of the crossed
edges' projections into the eight measured angular modes
in this write. A traversal from the lower address to the
higher adds the edge column. Its partner subtracts it.
At a swap the path follows the hand. In each band take
the [measured response](RECIPROCAL.md) and its native noise,

$$
D=C-O+hkG,\quad s^2=3(2+\alpha h^2k^2).
$$

Here $O$ is the opening average, $C$ the closing reading
and $G$ the signed loop reading. Divide $D$ and $T_i$
componentwise by $s$. In each write and band project off
the direction of the measured current $J/s$, keeping all
directions if it vanishes. Call the results $R$ and $t_i$.
This removes even an unknown scalar gain per write and
band. For a separate unit gain check retain all directions
and subtract $J$ from $D$.

Let $A_i,B_i$ be the predicted contributions of the triplet
and doublet to the plus amplitude. Set
$p_i=|A_i+B_i|^2$, $g_i=|A_i|^2-|B_i|^2$ and let $Z_i$ be the
plus indicator. Form one vector per write before scoring,

$$
W=\sum_i \frac{g_i(Z_i-p_i)}{p_i(1-p_i)}\,t_i,
\qquad S=\sum_{\rm writes} W\cdot R.
$$

Under the [native law](../unison_loom/law.py) the electric
and loop errors entering $D$ are independent centred Gaussians
conditional on the settings and signs. The opening average is
independent of the difference used to choose the transfer.
The measured loop term cancels the force. Signs have their
own random stream and do not influence later settings.
Thus $S$ divided by $\sqrt{\sum\|W\|^2}$ is standard normal
under this model whenever the denominator is positive.
This conditional test retains the shared impulse seen by
all the hands in a write. Treating those as independent
impulses would give the wrong error.

| Signs or control | Count | Standardized result | Information I | Expected shift at primitive action |
|---|---:|---:|---:|---:|
| All carried | 8,177 | −0.535 | 2.609 | 0.673 |
| Dipole only | 8,177 | 0.298 | 0.906 | 0.397 |
| Quadrupole only | 8,177 | −0.948 | 1.703 | 0.544 |
| First write | 714 | −0.256 | 0.227 | 0.199 |
| Vacancy or double survives | 3,045 | −0.277 | 1.350 | 0.484 |
| Unit gain subtraction | 8,177 | −0.637 | 3.849 | 0.817 |

The all-carried one-sided upper tail is 0.704. The rows overlap.
The last column uses the unconditional native standard deviation,
as derived below. The measured result uses the conditional one.
These comparisons are exploratory. They give no evidence for a
specific nonzero action. The primitive example fixes a scale
for sensitivity. It fails other [noise tests](THERMAL.md).

## 2b · Why does the coupled model predict a kick?

Use the [coupled central phase](PARTNER.md) after the opening
probe with $[X_j,P_j]=6i\epsilon_j$. Require a common action
within each band. At a transfer the hand applies
$\exp(i Y_i T_i\cdot(X-\bar X))$ with block values $1/3,-1/2$
for $Y_i$. Their midpoint cancels when summed over all
hands because $\sum_i T_i=0$. The centred block values are
$\pm5/12$. Each block has probability one half. Every hand
that exchanges is read and reset at that write. Thus an
incoming hand since its last reset has had no earlier
coupling of this kind. All of its intervening rotations
preserve the blocks.

For the specified independent Gaussian pointers and public
impulse, the following mixed moment holds within each band,

$$
\mathbb E[(Z_i-p_i) R_j]
=6\epsilon_j\,\frac5{12}\,g_i\,t_{ij}.
$$

This formula applies to the actual block amplitudes used in
the comparison. The table uses the nominal hand evolution
with the extra central coupling. It assumes the same
instantaneous angular coordinate during the contacts of a
write. No equilibrium or frequency reading enters the formula.

**Derivation with the opening pointer.** Retain its conjugate
coordinate $y$ with real Gaussian wavefunction. Opening
imprecision is $i\partial_y$ in this representation and the
probe shifts the field coordinate by $6\epsilon y$ in
physical momentum units. The pre-existing momentum drops out
of $D$. The measured magnetic force cancels even with this
shift. The closing imprecision and the two loop pointer
contributions are centred and independent of the preceding
hand read. What remains besides the source is the negative
opening imprecision transported through the interaction.
Equivalently it is the negative initial imprecision plus
the hand kick. These are two descriptions of one term.

Condition on a value of the commuting field coordinates
when integrating the pointer. The plus amplitude is
$f=A_i e^{i\phi}+B_i e^{-i\phi}$ where
$\partial_{y_j}\phi=6\epsilon_j(5/12)T_{ij}$.
The real part of $\bar f(-i\partial_{y_j}f)$ equals
$g_i\partial_{y_j}\phi$. The two interference terms
[cancel](SignImpulse.lean). Differentiating the real
pointer envelope contributes only an imaginary term.
Tracing the other hands gives zero extra mean because
their centred block weights cancel. The result is independent
of the value of the opening field. Integration, subtraction
of the mean impulse and projection give the formula.
The check differentiates the complete pointer wavefunction
numerically for several phases and actions.

## How much could a different sign reader buy?

Write $\lambda=6\epsilon(5/12)$ for a common coefficient.
For fixed settings the independent native signs give

$$
I=\operatorname{Var}_{\rm native} S=
\sum_i \frac{g_i^2}{p_i(1-p_i)}\|t_i\|^2,\qquad
\mathbb E_{\rm coupled} S=\lambda I.
$$

The latter equality uses the shared coefficient. For different
bands sum the corresponding products. The mean divided by
the native standard deviation is at most $\lambda\sqrt I$
for any statistic linear in the centred sign times the same
write's projected impulse, with coefficients fixed from
settings. Apply Cauchy-Schwarz to the coefficients multiplied
by $\sqrt{p_i(1-p_i)}$ and the mean vector divided by that
factor. The displayed statistic attains the bound at common
coefficient. The coupled model can have a different variance.
This constrains the response in native noise units.

For any binary projector $\Pi$ and normalized hand $\psi$
of equal block weights, let $L$ be plus one on the triplet
and minus one on the doublet. Then $\langle L\rangle=0$,
$g=\operatorname{Re}\langle L\psi,(\Pi-p)\psi\rangle$
and $g^2\le p(1-p)$. A deterministic read carries no such
contrast. Measuring the block itself attains equality.
It would require a different detector and lose sensitivity
to the relative phase. This argument also bounds changes of
clock rotation that preserve block weights.

**All 420 writes.** Sum path lengths without projecting away
any current. The [6,307 exchanges](feedback.py) give
$\sum\|T_i/s\|^2=20.7763+33.7676$ rounded up by band.
This uses every active path and needs no late amplitude
forecast. Under the [thermal noise limits](ACTION_CLOCK.md)
every band has $6\epsilon_j u<0.111405$. The specified
[fast timetable](PULSE_CLOCK.md) requires $2\pi u>7500$.
Even with the best coefficients and any block-preserving
timing, the response in this class is therefore below

$$
\frac5{12}\frac{2\pi(0.111405)}{7500}
\sqrt{20.7763+33.7676}<0.000288 .
$$

Even twelve million independent repetitions at these same
settings would yield less than one native standard deviation
of mean shift. The conditional limits on thermal preparation
and timing matter here. A coherent intervention, a different
measurement of the field or a higher-order statistic is
outside this bound.

## Reproduce

~~~sh
python -B -m model.candidate_laws.unison_spindle.sign_impulse
python -B -m pytest -q model/candidate_laws/unison_spindle/test_sign_impulse.py
~~~
