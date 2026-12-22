# Reading the complete four-label decay clock

On the exposed 23- and 45-dimer guides the four-label clock gives a positive lower bound for one light, electrically balanced excitation on the recorded lower-parent branch. This holds at both mouths, at both flight times, and on both tested reservoir preparations. The least lower excess over the cold parent and disconnected source is $1.4344\times10^{-8}$ per original simulated launch, including the two-outcome parent preparation and its error. All 16 comparisons use the same decoder on the complete band. Omitting the parent read leaves every lower excess at or below zero. [Counts and calibrations](results.json) · [Input tape](../clock_resolution/results.json.gz)

## What the clock records fix

The full tape records the exchange sign of the parent, the aperture charge, and the vacuum or nonvacuum read for every positive diagonal Fourier label below one tenth of the isolated parent phase. The remainder includes the other clock outcomes. The native aperture and complementary pointer check charge conservation. The independently calibrated external probe returns with probability one on the balanced branch and preserves its coherence, so it can read that same branch in front of any of the four clock labels. The broad tape marginalizes this redundant probe. [Charge and probe equations](../METHOD_NOTE.md) · [Native charge standards and count banks](../confirmation/README.md)

Exactly one positive phase $\phi$ lies below the independent phase cutoff on each guide. A separate ordinary contact-energy calculation puts its energy at 0.016019 or 0.008272 against a parent-based cutoff of 0.024145. With the lower-parent record in hand and before the aperture opens, let $A$ be the amplitude of that single mode times its terminal receiver coefficient. A purification can carry any unobserved stock. The ideal one-light clock-to-vacuum amplitude at label $j$ is $f_j A$, where the magnitude of $f_j$ is

\[
 |f_j|=\left|\frac{\sin(M(\theta_j-\phi)/2)}
                        {M\sin((\theta_j-\phi)/2)}\right|^4,
 \qquad M=2048,\qquad \theta_j=2\pi j/M.
\]

The terminal Majorana operator is linear in the normal modes. After a complete vacuum read its surviving row annihilates one incoming excitation. The squared terminal weights of the positive modes sum to one. Consequently the largest filter magnitude on **any** other positive mode bounds their combined row norm $b_j$. If the measured parent branch has upper probability $w$, the off-mode and opening amplitude error is at most $\sqrt w(b_j+1-s)$, with calibrated balanced-opening survival $s$. The full native preparation, meter and analyzer allowances are added to this bound to give $e_j$. [Native source and error budget](../confirmation/instrument.py)

For a count interval $[p_j^-,p_j^+]$ on the balanced, vacuum branch, the triangle inequality gives

\[
 (\sqrt{p_j^-}-e_j)_+ \le |f_j|\,\|A\|
 \le \sqrt{p_j^+}+e_j .
\]

All four intervals constrain one common amplitude. The reader intersects them and uses the outward interval for each $|f_j|$. The full-band light weight is exactly $\|A\|^2 \sum_{j=1}^4 |f_j|^2$ because the final labels are mutually exclusive. The heavy-mode response at the fourth 45-dimer label can reach 0.751. That label retains its counts and its uncertainty. Its clicks alone do not establish light emission. Using one worst-case error for the whole band gives an inconclusive comparison on 45 dimers. [Finite norm and disjoint-label identities](FullBand.lean) · [Count decoder](read.py)

The calibration constructs the two native open-chain matchings with angles $-1/8,+1/8$. Each eigenphase of their product $R$ is on the principal branch since $\|R-I\|\le4\sin(1/16)<1/4$. Rational residuals of every eigenvector of $(R^T-R)/(2i)$ enclose each eigenvalue in a disjoint interval. The exact rotation coefficients lie within $8/2^{60}$ of the rational product in operator norm. The phase enclosures have radius $5\times10^{-12}$. Interval trigonometry supplies the clock weights. The clock calculation uses no decay counts. The statistics use the original $2^{32}$ simulated launches per bank, a simultaneous 1% error budget over at most 400,000 count comparisons, and the sampling-grid allowance. Both rail signs from the first meter are retained for each exchange outcome, with $10^{-8}$ absolute herald error charged in each arm. [Spectral enclosure](calibrate.py) · [Native herald](../parent_preparation/README.md)

## Complete lower excesses

Each entry is the smaller lower bound over the two mouths, per original launch. The background is the larger upper bound from the cold and disconnected arms. The live injected-bath controls and all parent-omission results appear in the receipt.

| Dimers | Flight periods | Connected reservoir | Isolated exchange product |
| ---: | ---: | ---: | ---: |
| 23 | $4n$ | $2.8422\times10^{-4}$ | $1.1611\times10^{-5}$ |
| 23 | $9n$ | $3.0013\times10^{-4}$ | $1.2773\times10^{-5}$ |
| 45 | $4n$ | $2.3183\times10^{-5}$ | $1.4344\times10^{-8}$ |
| 45 | $9n$ | $2.2984\times10^{-5}$ | $1.7331\times10^{-8}$ |

This inference uses exposed records. The inferred weight is a property of the incoming light component on the observed lower-parent branch of the powered guide. Individual broadband clicks can contain coherent heavy-mode amplitudes. The higher distal sign, release into a detached guide, and a weak-interaction species assignment make separate claims. Redirecting balanced vacuum counts to the charged exit, retaining only the edge-bin clicks, or making the hot and cold records identical defeats the light excess. [Failure cases](test_read.py)

Run `python -B -W error read.py` and `python -B -W error test_read.py` here with the RER Python environment. Run `lake env lean /path/to/FullBand.lean` from RER's `Lean` directory.
