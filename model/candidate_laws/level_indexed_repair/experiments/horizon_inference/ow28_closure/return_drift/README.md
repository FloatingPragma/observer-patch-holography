# A later report can return in fewer caller ticks

On the 95-contact Level 202 path, a report issued during caller credit 6 was confirmed on credit 248. A later report, issued during credit 751, was confirmed on credit 791. The respective target credits were 46 and 115. The incoming payer at each endpoint was the same in both cases. Even allowing a full tick to issue each report, the later round trip took **at least 201 fewer caller ticks**. [Original two-endpoint books](../../../particle_identification/propagation/ordinary_front/radar/README.md)

### What is timed?

The caller and target pass on the greatest peer credit they have learned. Enrol caller credit $i>0$ when the target first hears exactly $i$ on its own credit $j$, and the caller first hears exactly $j$ on its credit $k$. Both observers must have issued a payment while holding the corresponding credit. The native elapsed-credit reading is $k-i$. On a steady caller clock the issue can fall anywhere in credit $i$, so a decrease from $D_1$ to $D_2$ is at least $D_1-D_2-1$ ticks. Erasing the source bit preserved every matched trip.

The table gives the largest conservative decrease among **all** comparisons with the same two incoming payers. That condition fixes the last payer on each leg. The interior route and the time spent handling or relaying a report can change. “Later half” uses the last half of the matched trips in issue order, including the middle trip when the count is odd. [Bounded plan](PLAN.md) · [Whole-sphere plan](WHOLE_PLAN.md)

| Screen | Contact depth | Exact trips | Whole panel | Later half |
| --- | ---: | ---: | ---: | ---: |
| Bounded Level 202 | 5 | 102 | 11 | 7 |
| Bounded Level 202 | 95 | 27 | 201 | 111 |
| Complete Level 0 | 5 | 3 | No positive bound | No repeated payer pair |
| Complete Level 1 | 5 / 11 | 153 / 22 | 9 / 9 | 8 / 5 |
| Complete Level 2 | 5 / 23 | 293 / 78 | 14 / 31 | 13 / 14 |
| Complete Level 3 | 5 / 47 | 175 / 206 | 10 / 123 | 7 / 103 |

Level 0 is the held exception. For caller 16 and target 13, the two reports through the repeated payers took seven credits each (72→79 and 77→84). The third took four (85→89) through different payers. The near and far selection identified the same target there. All 930 exact trips on the four complete spheres are included. [Whole-sphere records](whole-books.json.gz)

### Which cosmological interpretation does the decrease test?

Suppose both endpoints have fixed comoving positions, ordinary light traverses the same comoving length on each leg, the mirror waits a constant proper duration, and caller ticks are affine in its proper time. For a nondecreasing scale factor $a(t)$, differentiating the fixed one-way distance integral gives $dt_{\mathrm{arr}}/dt_{\mathrm{em}}=a(t_{\mathrm{arr}})/a(t_{\mathrm{em}})\ge1$. The two legs compose with the fixed wait, so the total return delay cannot decrease. The positive native bounds reject this combined interpretation for these report paths. The books alone leave changing routes, turnaround and clock calibration available. A physical interpretation of the change needs independent path and clock calibration. [Comoving light-distance relation](https://ned.ipac.caltech.edu/level5/Hogg/Hogg4.html)

### A fourth-echo forecast for a calibrated light experiment

In a flat exponential model with $a(t)=e^{Ht}$, a comoving separation and a constant mirror wait $w$, each one-way light leg subtracts the same positive constant from $X=e^{-Ht}$. For emission $t$ and return $R$, this gives $e^{-HR}=e^{-Hw}e^{-Ht}-K$, with $K>0$. No clock origin or distance is needed for the following test. Emit at three equally spaced caller times with spacing $s$. Let $p,q$ be the two return gaps. On the expanding branch $s<p<q$, the equation

$$
e^{-H(p-s)}\frac{1-e^{-Hq}}{1-e^{-Hp}}=1
$$

has one positive root: the left side decreases from $q/p$ to zero. The measured first delay fixes $w$, which must be nonnegative. A fourth equal-spaced emission has the predicted return from continuing the geometric progression of differences in $e^{-HR}$. A nonpositive forecast for $e^{-HR}$ means no finite return **if the exponential model continues indefinitely**.

For emissions at times 0, 1 and 2, take returns $-\log_2(23/32),-\log_2(11/32),-\log_2(5/32)$. These recover $H=\ln 2$ and $w=\log_2(4/3)$, and predict the return from emission 3 at caller time **4**. The independent light-leg generator checks 65 finite fourth returns and eight beyond the ideal horizon. The native credit reports have yet to establish this equal-emission light protocol. If the fixed Level 202 screen area is independently identified with a de Sitter horizon and a caller tick calibrated to a Planck time, the corresponding $H$ is $9.66\times10^{-62}$ per tick. For delays bounded by 250 ticks over 745 ticks of calibrated emissions, the predicted increase is at most $745(e^{250H}-1)\simeq1.8\times10^{-56}$ ticks, far below one credit. Allowing the 202 issuance windows increases the span bound to 746 ticks. These are conditional scale and resolution estimates. [Horizon premise](../README.md) · [Exact-model forecast and numerical controls](echo_scale.py)

The [modular-clock test](modular/README.md) checks whether a nonlinear optical calibration could explain the sequence of returns.

Run `python3 -ISB read.py` for every matched-payer and unrestricted result, with the two extremal trips identified. Run `python3 -ISB echo_scale.py` for the forecast controls and `python3 -B whole.py` with NumPy and a C compiler to regenerate the whole-sphere archive.
