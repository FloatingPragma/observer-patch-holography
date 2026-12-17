# One holder predicts the other homes without knowing the launch

**OW-04 · 2a.** Ask one holder about charge once or twice per copy.
In all twelve [World paths](FIELD_SITES.md), **each of the 38 holders**
can predict eight later unmonitored frequencies at each other home.
The proof allows every pure or mixed input on the calibrated
one-contrast path, including unknown stationary contributions.
Two simulated banks per holder give **1,376 withheld frequencies**
within .0013 of the forecasts. No phase pulse or prior position
distribution enters the decoder.

[Protocol](blind_memory.py) · [Simulated counts](blind_memory.json) ·
[Interval checks](test_blind_memory.py) · [Single-time comparison](LOCAL_MEMORY.md)

## What the observers need

**2b · Registration.** Level 202, job `20261216-v5-r13952-02`, shot
zero, [manifest](../../cloud/receipts/level202-r13952/manifest.json)
SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
Observer 0 and six peers register the same active homes and exterior
doubles. Keep the [release](FIELD_RELEASE.md), charge sector, fixed
exterior and recorded contact order. In particular the archive's
zero-internal-field reference fixes the potential. Each possible
charge position carries its required links. Changing this calibration
can change the forecasts.

The window can start arbitrarily late. Match full list ends by
counting each holder's scheduled visits and waits from the same
phase. Absolute age may vary across copies, provided every setting
samples the same mixture at relative zero. Earlier stops used in
calibration and later stops used for validation are on independent
copies. These are follow-ups to the reconstruction. Activation,
repeatable preparations and meters are supplied. No proper duration
is assumed.

**2a · Detector.** A hit means the local charge equals the distinctive
value. Use an ideal two-outcome projective record. A miss must leave
the other positions coherent. In particular, copying the location
everywhere and then hiding it from the reader is a different operation.
A first hit localizes the contrast without removing it. No later
control depends on either answer.

| Homes | Single questions | Gaps in double questions | Training settings | Unmonitored targets |
|---:|---:|---:|---:|---:|
| 3 | 0–7 | 4 | 12 | 8–15 |
| 5 | 0–15 | 1, 3, 5 | 55 | 16–23 |

At each gap use all pairs within the single-question window.
Score **miss then hit**, divided by all attempts. Only the training
holder is asked. Each target copy is allowed to run freely up to
one other holder's question.

## Why the second question resolves an ambiguity

Let $U$ be one calibrated list and $v_t$ row $x$ of $U^t$. A single
question uses row $v_t$. A miss at $t$ followed by a hit at $t+k$
uses
$$
 v_{t+k}-(U^k)_{xx}v_t.
$$
This subtracts the amplitude passing through $x$ at the first question.
A row $v$ gives the probability $\mathrm{tr}(v^*v\rho)$, with $\rho$
the common input on the dressed positions. Each row gives a known
constant on $I/d$ plus a linear function of $d^2-1$ real unknowns.

For **every** holder the training matrix $D$ on those unknowns has
$\det(D^\top D)>0$. The [proof](test_blind_memory.py) uses 192-bit
intervals and the native swaps and fluxes. For training and target
constants $a,b$ and target matrix $F$, predict
$$
 b + F(D^\top D)^{-1}D^\top(\text{training rates}-a).
$$
Only the reader's registered path and transfer rule set the weights.
The result holds at arbitrary later stops in exact arithmetic. The
error check below covers the eight stated stops.

The **number of distinct gaps** is minimal for recovering all launch
comparisons with this class of single and double questions. Mixtures
of the $d$ stationary modes have $d-1$ free weights. Single questions
give just one probability. For each gap the hit-hit rate is this
probability times $|(U^k)_{xx}|^2$. Apart from normalization, only the
miss-hit rate can add a constraint. Fewer than $d-2$ gaps leave a
nonzero direction around equal weights. This lower bound concerns
complete recovery. Some targets alone may need less information.

For example, vary the three equal stationary weights on the first
path along the cross product of the detector's modal weights with
$(1,1,1)$, scaled to largest absolute change .3. At 1512738930 all
single rates remain exactly equal forever, yet a remote probability
changes by more than .01. The four-list miss-hit rate at the reader
changes by more than **.118**.

## Two or three marks suffice to test static placement

These controls use separate copies and play no part in decoding.
Let $n$ be 8 or 16. Choose the first stop uniformly over
$0,\ldots,n-2$ independently of the preparation. For **any** input,
the chance of a hit followed by a miss one list later exceeds **.020**.
A mixture of fixed placements with faithful, nondisplacing readout
gives zero, even when every single-time frequency agrees.

Next choose the first stop uniformly over $0,\ldots,n-3$. Compare
the probability of hits at both ends of two lists, with or without
a local question in the middle whose answer is ignored. Given a
first hit, write $s=U_{xx}^2$ and $r=(U^2)_{xx}-s$. Adding the question
changes $|s+r|^2$ to $|s|^2+|r|^2$, a gain above **.20**.
The all-attempt gain exceeds **.006**. Specifically, let
$G_h=\sum_{t=0}^{h-1}v_t^*v_t/h$. The interval proof checks positive
leading minors of
$$
 (1-|U_{xx}|^2)G_{n-1}-.020 I,\qquad
 -2\Re(\bar s r)G_{n-2}-.006 I .
$$
Thus neither comparison depends on selecting successful launches.
The middle question rejects a noninvasive model of pre-existing
binary histories. An invasive classical meter can disturb a trajectory.
These tests alone cannot exclude that explanation or establish a
changing unmonitored marginal for stationary inputs.

## Withheld counts and uncertainty

Each path uses two simulated preparations. One draws uniformly
from three unreported release ages of the archive's sharp launch.
The other draws uniformly from all dressed positions, producing a
stationary single-time profile. The latter is a supplied control.
For example, 1512738930 predicts .145600 and .526215 at stop 8
for 1512738942 and 1512738943 in the first bank. They record .145977
and .526651. The hidden ages were 2587, 858 and 2433 lists.

There are $N=2^{22}$ trials per setting. Put
$e=\sqrt{\log(2\cdot1528/10^{-6})/(2N)}$. Weighted Hoeffding with
a union bound across both banks and all holders gives simultaneous
allowances $e$ on the flip rates, $\sqrt2e$ on middle-question
differences and $e\sqrt{1+\|w\|^2}+10^{-8}$ on each held comparison
with decoder row $w$. The 1 accounts for independent validation.
The implemented norms are below 2.83 and response errors on every
coefficient below $10^{-11}$. Each held allowance is below .0049.
Even after sampling error, the two control minima exceed .075 and
.037. Systematic errors in calibration or consistency of the input
are outside these bounds. The schedule was chosen for conditioning
before forecasting, with the twelve registered paths already known.

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_04
.venv/bin/python -B -Werror -m "$p.blind_memory"
.venv/bin/python -B -Werror -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_blind_memory" "$p.test_field_release"
~~~
