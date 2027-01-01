# Two contacts distinguish a rhythm from a reversible decay

**2a · P on the [two bounded Level 202 placements](../README.md).** After the grant at Y a stationary reversible two-state process reproduces every adjacent pair frequency of P's joint reading. Two contacts apart, that process predicts positive covariance. The measured covariance is **−1/64** on both placements. The same negative value occurs after the grant at F and on the ordinary release.

## How P measures the joint signal

At P = 662994 or 1728332 take each complete intake group containing one H receipt. P can delimit groups by its own three outgoing payments. Let S and F be the bits for whether each of the two branches paid P in that group. Read

$$Q=(S-F)^2.$$

This is one exactly when one branch alone answered. As a second clock count **every** incoming receipt at P. On each of those dates display Q from the **preceding complete group**. This avoids using a payment that has yet to arrive. Group 24 supplies the first displayed value. Neither clock uses simulator steps.

Use the first eight groups, 25 through 32, as a repeating template. They contain 17 receipts on each release. The two clocks therefore predict different sequences. Both repeat exactly over the next seven turns. Use each possible origin in the first of those seven turns once, weighting them equally on the chosen clock. The distribution of a full turn of readings stays unchanged when the starting block is shifted through the later data. This is finite stationarity under that choice of origins. It makes no claim about how often a late observer encounters those origins.

The [reader](read.py) compares every predicted pair count with **actual later pairs**, at lags 0 through 48 contacts and 0 through 102 receipts. Only the predictor repeats the template. These are held portions of an existing archive. The original experiment had already exposed the periodicity.

| Release | 64 times contact covariance at lags 0, 1, 2, 3, 4 | 289 times receipt covariance at lag 8 | Full word invariant under reversal, contacts / receipts |
|---|---|---:|---|
| Ordinary | 15, −1, −1, −1, −9 | −49 | no / no |
| Two at F | 15, −9, −1, 7, −9 | −15 | yes / no |
| Two at Y | 15, 7, −1, −9, −9 | −36 | yes / yes |

Each row holds separately at both sites. Reversal here reads the scalar displays in reverse order, with the same equally weighted origins. It leaves their values unchanged. A physical operation exchanging sends and receipts would require a separate test.

## What fails even on the reversible word

For a stationary time-even scalar with a self-adjoint Euclidean transfer T, centre the reading by its mean and call its vector v. Then

$$C(2k)=\langle v,T^{2k}v\rangle=\|T^k v\|^2\geq 0.$$

This is the single-reading reflection inequality across a date. It allows hidden memory and even signed eigenvalues. Every contact series fails at lag two. Every receipt series fails at lag eight. For Y the full word passes reversal on both clocks, so reversal alone would miss the obstruction.

For a positive control, Y gives adjacent counts 2, 1, 1, 4 for 00, 01, 10, 11 over eight origins. A continuous reversible relaxation with stationary probabilities $(3/8,5/8)$ gives precisely those counts in expectation. Its one-contact flip probabilities are $1/3$ from zero and $1/5$ from one. If $\Pi$ has both rows equal to the stationary probabilities, the transitions are

$$P(t)=\Pi+(7/15)^t(I-\Pi).$$

This is a stochastic semigroup for all nonnegative t. Its centred covariance is $(15/64)(7/15)^t$. Thus it passes reflection positivity and predicts $C(2)=49/960$, **1/15 above** the measured value. In fact that prediction is the lower bound $C(1)^2/C(0)$ for any self-adjoint transfer by Cauchy–Schwarz. The control is a mathematical comparison.

A single sinusoid of uniformly random phase would give $C(2)=2C(1)^2/C(0)-C(0)$. All six histories fail this identity on both clocks. The repeating multi-harmonic template succeeds. The [classical door calculation](../COUNTS.md) already explains that repetition.

## Would unequal durations help?

Suppose the display holds each value for a positive duration and those durations repeat with the word. They may vary arbitrarily within the turn. Give the start a uniform **elapsed-time** phase over the resulting period L. For the centred, piecewise constant display q, its time covariance obeys

$$K(t)=L^{-1}\int_0^L q(u)q(u+t)\,du,\qquad
\int_0^L K(t)\,dt=L^{-1}\left(\int_0^L q(u)\,du\right)^2=0.$$

The variance is positive and K is continuous. Consequently K is negative at some lag. This excludes a stationary continuous Euclidean interpretation of that entire periodic display for **any such durations**. The negative lag may depend on the durations. Only the two discrete comparisons above are measured.

Nonrepeating waiting times, biased observation dates and other detector or reflection rules remain open. These comparisons do not select proper time or an excitation energy. Run `python3 -IBS read.py` here to check the [original books](../books.json.gz), both clocks and the control.
