# Read a relative phase from the chance of a payment

**Home 5 and home 15 can predict a different pair of readings at
5 and 1.** The detector sees a quiet load comparison and whether
a reserve payment then succeeds. Two orientations of the first
comparison reveal a relative phase that first-payment rates and
immediate reversals both miss.

[Native branches and independent operator calculation](phase.py)
· [Results](phase.json) · [Clock calibration](VOLUME.md)

## 2a · First calibrate the populations

Use copies of funded AA. Change only the initial hand at 5. Neither
5 nor 15 has any preparation question. On successive local questions
at both ends ask first for a payment 5 to 15, then one back.
Record the first success probability and the joint probability of
both successes. Condition on the settings. Keep failures in the
denominator. The numbers here are calculated probabilities of
Duet comparisons. No global time or fitted exposure enters.

On the three calibrated levels 0, 1 and 3 at 5 the first probabilities
$a_g$ are .760429, .809472 and .895614. A successful payment
multiplies the donor's ready rate by $\exp(1/32)$ and the recipient's
by its reciprocal on each fixed level. The reverse is funded.
The successful reserve filters are diagonal, so the two readings for
populations $w_g$ over the three score groups are

$$
m_1=\sum_g w_g a_g,\qquad m_2=\sum_g w_g a_g^2.
$$

Along with $\sum_g w_g=1$ these give three independent equations
because the $a_g$ are distinct. This measures populations only.
The following two supplied preparations match on **every one of
the 60 directed first-payment probabilities** and on the twenty
inferred clock rates.

| Opening at 5 | First success | Both successes |
| --- | ---: | ---: |
| Level 1 | .809472 | .655245 |
| Levels 0 and 3 with upper weight .362787 | .809472 | .659470 |

The excess is exactly $(a_1-a_0)(a_3-a_1)$. An incoherent mixture
with the same weights also gives that excess. Any account using
only a fixed scalar success probability and its unchanged reverse
misses it.

## Predict a second contact

Now supply hands supported on levels 0 and 1 at 5. On fresh copies
ask a load question on 5–15 followed by a reserve question from
5 to 15. Both are the next questions on **both** local lists.
Record the probability that the load comparison is quiet with both
ready and the payment succeeds. Compare both orientations of the
load setting. Repeat at 5–1 only to test the forecast. A trial with
a wait on the first question remains in the denominator.

Use the ready filter $K$, the diagonal ready probabilities $P=K^*K$
and the specified [turn](../../candidate.py) $U_s$ at 5. The other end
remains in the upper doublet, so its initial rate $p_j$ holds on both
questions. Its value comes from the [motion calibration](VOLUME.md).
The probability effect for this word is

$$
H_s=p_j^2 K^*U_s^*P U_s K .
$$

Subtract the diagonal prediction from the measured probability.
On a launch with amplitudes $c_0,c_1$ the remainder is the scalar
product of $(\Re H_{01},-\Im H_{01})$ with the two components of
$2\bar c_0 c_1$. The two rows at 5–15 are independent. Invert them
to predict the two probabilities at 5–1 using its own turns.
The specification supplies the operators. The input populations
come from the direct payments above. Neither test reading at 5–1
enters the inversion.

The following equal-weight launches have opposite coherence along
the direction perpendicular to the first row. The first load setting
alone leaves them indistinguishable. In the two right columns the
predicted and directly enumerated probabilities agree.

| Launch | 5–15 setting 0 | 5–15 setting 1 | 5–1 setting 0 | 5–1 setting 1 |
| --- | ---: | ---: | ---: | ---: |
| Plus | .616965 | .617850 | .576929 | .583614 |
| Minus | .616965 | .616080 | .583136 | .576450 |

The program also checks two signs along the first response and
two with unequal populations. All twelve predictions agree within
$2\,10^{-12}$ in the native calculation. The two linear systems
have condition numbers about 1,531 for populations and 18.66 for
coherence. These tolerances describe arithmetic agreement only.

**Controls.** When 5 answers ready but 15 waits on the load question,
the turn is absent. Each opposite pair gives identical probabilities
for this reply followed by a payment. Averaging the signs erases
the difference and gives the diagonal forecast. The separated
readings require coherence in this calibrated two-level account.
A more general instrument with internal memory remains possible.

**1 and 2b · Scope.** The two payments return a reserve half in the
first test. The phase test uses a local turn and a payment on a
separate preparation. It establishes neither propagation of the
phase between distant homes nor a spatial rotation. For OW-03,
06, 07 and 30, a rest frequency, spin, exchange sign and massive
dispersion still require the corresponding physical calibrations.
See also the [phase at rest](../frames/STAR.md) and the
[independent ready clock](../face_clocks/PHASE.md).
