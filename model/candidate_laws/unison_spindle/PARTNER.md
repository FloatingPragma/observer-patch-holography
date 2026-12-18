# What would the hands feel if they measured a difference?

**2a · Observer measurements.** A second oscillator with opposite
clock direction can conceal a large thermal fluctuation. Observers
have a way to test which combination reaches the hands. Of the
first-write signs, 714 follow an exchange. They retain interference
that a direct read of one hot component would nearly erase.
A [separate test of the current](RECIPROCAL.md) limits the interpretation.

[Paired calculation](paired.py) · [Scores](paired.json) ·
[Unequal weights](partner.py) · [Results](partner.json) ·
[Hand paths](contact.py) · [Measurements](contact.json) ·
[Feedback](feedback.py) · [Bounds](feedback.json) · [Tests](test_partner.py)

## One clock for both components

Use the [same measurements and angular frequencies](THERMAL.md)
from all eight Spindle histories. At each frequency try the
[two-oscillator thermal purification](https://arxiv.org/abs/1810.05151)
with amplitudes proportional to $e^{-zn}$ on equal occupation pairs,
where $z=\theta/(2u)$. Reflect the momentum of the second oscillator
in quiet coordinates. Its opposite modular evolution now rotates
both sets of coordinates together. Call the pairs $A,B$.
Their respective commutators are $2i\kappa,-2i\kappa$ and
different pairs commute. Each has covariance $\kappa\coth z\,I$
and their cross covariance is $\kappa\,\operatorname{csch}z\,I$.
These follow by summing the geometric series of occupation weights
and its derivative. Take primitive $\kappa=1/6$ for this comparison.

Let the apparatus measure $A-gB$. Give the first component the
whole classical drive for now. Write $2i\epsilon$ for the public
commutator and $v$ for one quiet variance. Then

$$
\epsilon=\kappa(1-g^2),\qquad
v=\kappa[(1+g^2)\coth z-2g\,\operatorname{csch}z].
$$

* Equal weights give commuting readings with variance
  $2\kappa\tanh(z/2)$. Reversing the sign gives
  $2\kappa\coth(z/2)$. Independent copies give $2\kappa\coth z$.
  The quiet difference alone is a classical Gaussian explanation.
* With $g=e^{-z}$ one gets $v=\epsilon>0$. This is the vacuum of
  the accessible pair. Its pure reference does not give faithful
  thermal modular flow on that pair. The opposite combination has
  variance $\epsilon(2\coth^2 z-1)$.
* Require the **accessible** oscillator to have the same quiet
  modular rotation as the hand. A positive Gaussian oscillator at
  that rate needs $v=\epsilon\coth z$. Subtracting gives
  $2g(g\cosh z-1)=0$ after multiplication by $\sinh z/\kappa$.
  Besides a direct read, the only real scalar choice with unit
  direct gain is $g=\operatorname{sech}z$. It gives
  $\epsilon=\kappa\tanh^2 z$, $v=\kappa\tanh z$.
  This is a legitimate faithful thermal reference for the observed
  oscillator. Its action in the measured normalization depends on
  the band. Measuring only this combination cannot identify a
  second physical channel. A single Gaussian mode with these same
  parameters and drive gives identical public statistics.

In each case the quiet calculation precedes the displacements,
contacts and resets. The modular reference for the hand is supplied.
No modular automorphism of the full irreversible repair is assumed.

## What the recorded analogue values say

For the standardized, driven three-report process the covariance
is $I+\Delta$, with $\Delta=vUU^T+\epsilon^2VV^T$ from the
[opening and kick maps](../unison_loom/quantum_surface.py).
Each probe has its original Gaussian imprecision. An electric probe
kicks $X$ with variance $3\epsilon^2$. The loop probe kicks $P$
with variance $3\epsilon^2 k^2/\alpha$. This includes back reaction
from the probes. The first comparison still transports hands with
the mean link. The next sections remove that simplification.

These are log likelihood gains in nats against Spindle on 3,672
withheld analogue values. F30 and F60 name the
[extra turns](WINDING.md) at fixed sign calibration. The last
two rows use the same nonlinear drive as the first.

| Read | Ordinary | F30 | F60 |
|---|---:|---:|---:|
| Equal difference | −34.26 | 0.0000023 | below $10^{-10}$ in magnitude |
| Equal sum | −210.69 | −1,239.09 | −2,163.02 |
| Independent copies | −170.75 | −1,194.73 | −2,118.66 |
| Vacuum combination | −99.73 | 0.0000045 | below $10^{-10}$ in magnitude |
| Faithful combination | −41.64 | 0.0000023 | below $10^{-10}$ in magnitude |

[Faithful calculation and output](reciprocal.json) · [Methods](reciprocal.py).
An almost zero score difference means these measurements have
little power to discriminate. It gives no evidence for the chosen
turn count.

## Do other measurements see one side?

**First closing and second opening.** These read the same
momentum in the reference calculation. Their differences have
summed square divided by six of 74.63 across 64 modes.
Suppose the two reads instead differed in mirror gain by $d$.
With the same direct gain and no intermediate coupling to this
component, independent added errors leave a variance floor
$d^2\kappa\coth z\,Q_{PP}$. At F30 a common absolute mismatch
has upper limit 0.000840 at lower tail 0.025. Opposite signs
with $|d|=2e^{-z}$ give lower tail below $2.3\times10^{-209}$.
This tests the specified ideal two reads. Intervening feedback
correlated with the mirror would need its own calculation.

**First signs after exchange.** At the first write each transported
hand starts with one free turn. From the settings compute its
triplet and doublet amplitudes. At the ordinary clock write the
probability as $b_i+\Re C_i$ with $b_i$ the incoherent sum.
Choose $w_i=\Re C_i$ before reading the binary signs $Y_i$.
Compute the score $\sum_i w_i(Y_i-b_i)$.
The recorded value is **37.4828**.

A centred field phase changes the probability to
$b_i+\Re(C_i e^{i\delta+i r_i\xi})$ for a shared standard Gaussian
vector $\xi$ and the known high slip $\delta$. Each exchanged
hand accumulates the signed edge projection on its path, times
the block separation $5/6$ and the appropriate fluctuation scale.
Integrate over the same vector for every hand in a run. The
Gaussian characteristic function gives factors
$\exp(-\|r_i\pm r_j\|^2/2)$ for pairs. Use Bernoulli variance on
the diagonal. This retains correlations between signs.

| F30 control | Mean score | Variance |
|---|---:|---:|
| Calculated link alone | 35.5781 | 3.8738 |
| One hot side | near zero | 8.5407 |
| Vacuum combination after opening probe | 35.5781 | 3.8738 |

For the hot side Cantelli's inequality bounds the chance of a
score this high by 0.00605. The conclusion survives the indicated
opening disturbance. It does not exclude the ordinary one-sided
clock. The 714 signs are in the existing settlements. No additional
mirror measurement has been made.

## Let each exchange disturb the oscillator

**1 · Coupling and 2a · joint read.** At each crossing insert the
central phase from the instantaneous difference $X-\bar X$ after
the opening probe, projected onto that edge. The calibrated link
already contains the mean. Keep all other components unchanged.
Use $Y=\operatorname{diag}(1/3,1/3,1/3,-1/2,-1/2)$ for the
Hermitian generator. The carried hand now interacts with the
oscillator itself. The same unitary also kicks its conjugate
momentum. The extra phases commute with the pulses and with the
other central phases in this write.

At write $t$ let $T_{ti}$ be the net signed eight-dimensional path
of hand $i$, following swaps. Their sum is zero because both
directions occur. The inserted interaction has generator

$$
D_t=\sum_i Y_i\, T_{ti}\cdot (X_t-\bar X_t).
$$

Compare the two experiments by replacing one write at a time,
starting from the end. The previous writes still use mean
transport. On that input the hands are independent of the
oscillators. Each hand has block probabilities one half, from
preparation, block preservation and reset for either sign.
The common generator mean cancels by the zero path sum.
Its block standard deviation is $5/12$.

Purify the input. The trace distance introduced by this write is
bounded by $\|(e^{iD_t}-I)\psi\|\le\sqrt{\langle D_t^2\rangle}$.
Later physical operations cannot increase this bound, even with
all later disturbances retained. The total cost is therefore at most

$$
\frac5{12}\sum_t
\sqrt{\sum_{i,j}T_{tij}^2\,\operatorname{Var}(X_{tj})}.
$$

Use the unconditional variances just before the loop probe,
including previous pointer kicks. The test also propagates the
two-dimensional covariance directly and replays the opposite
endpoint's record in a different legal order.

For the mean-transport experiment the Gaussian contribution to
total variation is at most $\sqrt{\sum\|\Delta\|_F^2/8}$ by the
Gaussian relative entropy formula, $\lambda-\log(1+\lambda)
\le\lambda^2/2$ for positive eigenvalues and Pinsker's inequality.
Add the [sign bound](WINDING.md) and the interaction cost.

| Public read | F30 total bound | F60 total bound |
|---|---:|---:|
| Vacuum | 0.03182 | 0.00001957 |
| Faithful | 0.02400 | 0.00001384 |

These upper bounds apply to any decision on the **specified**
10,080 analogue values, 10,163 active signs and 1,600 private
seals, conditional on the settings and load histories. Pooling
private seals would require an extra exchange. The bounds use
all 6,307 hand exchanges and equality of the ideal conditional
means by construction. No late nonlinear numerical replay enters.
They establish compatibility of a finite menu when the first
component receives the drive. They leave open locality of the
apparatus, the action scale, and which variable the current
actually drives. [Test that last premise](RECIPROCAL.md).
