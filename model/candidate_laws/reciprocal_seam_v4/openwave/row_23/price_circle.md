# A charged preparation screens one train and enhances another

**Holder 2 measures .98687725 and 1.02580295 times the direct electric response.** Keep eight equal pulse slots, the power per slot, launch, receiver and visits fixed. Change how long the sign persists. Five earlier charge contrasts predict both responses. A positive spectral measure below the sweep Nyquist frequency fails even with arbitrarily many hidden lines.

[Calculated rates](price_circle.json) · [Replay](price_circle.py) · [Independent interval checks](test_price_circle.py) · [Comparison with a different positive response](../threshold_readout/positive_action.md)

## 2a · One station, two scales

Use the [deposited Level 1 path](../probe_scale/response.py) 2 → 5 → 7 → 4, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The [free rule](../../SPEC.md) visits the middle then the two outside contacts per sweep. Match each holder's continuing counts including waits. These simulated follow-ups supply stocks, horizons, loops, sign controls and detectors.

Release labels 5,1,1,5. Four held colours at 12,16,1,3 each send one third through holder 0 to 4 along the receipt's paths. In thirds, each internal reading equals the prefix charge plus the corresponding integer circulation from (7,3,−4). This background was selected for a visible contrast. Keep faces parked. Before starting the test let the launch age freely for the sum of eight independent uniform draws from 0 through 31 sweeps. Pool all ages.

Each first count, add a signed integer d to the first circulation and undo it before the second count, as in the [susceptibility test](../threshold_readout/susceptibility.md). Hold the exterior fixed within each count. This supplied operation must preserve coherence without an extra word-dependent phase. The change of electric price cancels on removal because that cut waits. Its intervening phase matters. We exclude the exterior's common phase and make no claim about controller work or total work of changing active sets.

At 2 set X to +1 on a colour, −1 on a lower. The first cut reads \(e=6+2X\) before a pulse. Use eight slots, drawing an independent fair sign per block of L consecutive slots and setting d equal to that sign. On fresh trials stop at a uniformly sampled slot and read the lower there during the wait. With \(p_-,p_+\) the rates by current sign, record
\[
 G_L=\mathbb E[d(e+d)]=1+2(p_--p_+).
\]
Indeed the guide price \(\chi(e+d)^2\) has slope \(2\chi(e+d)\), also its exact central unit difference. Thus G measures the sign-correlated local price slope normalized to direct response. Its change comes from the mobile charges' response to **earlier** pulses. No cut is read twice in a trial.

| L | Lower given − | Lower given + | G forecast | G direct |
|---:|---:|---:|---:|---:|
| 2 | .556854 | .563415 | .98687725 | .98687725 |
| 8 | .566835 | .553934 | 1.02580296 | 1.02580295 |

Independent signs every slot give exactly 1. A uniform mixture over the six sharp placements also gives 1 for any L because each sign history preserves that mixture.

## Forecast without a train

Calibrate each link separately by [transfer and odd sign](front_tariff.md) on sharp copies. Use the first outer visits on this launch and the first middle visit on 5,5,1,1. Changes of squared readings on exchange are 48, −8, 56 in path order. With transfer P and odd O put \(z=(1-2O)/P\), \(c^2=1+z^2/4\). On the short branch \(0<cg<\pi/2\), \(g=\arcsin(c\sqrt P)/c\) and \(\chi=zg/\Delta(e^2)\) give \(\pi/4,1/108\) on all three. This uses the specified price form.

Let F be a sweep. Up to a scalar the pulsed sweep is \(F\exp(-4i\chi dX)\). Use a **single** pulse ±21 and record the lower at 2 after n full sweeps, including the first. Since \(X^2=I\),
\[
 R_n=\frac{p_n(+21)-p_n(-21)}{\sin(8\chi\,21)}
 =-\frac{\partial_d\langle X(n)\rangle|_0}{8\chi}.
\]
For stationary populations \(w_i\) in sweep modes \(e^{-i\theta_i}\),
\[
 R_n=\sum_i w_i\sum_j |X_{ij}|^2\sin(n(\theta_j-\theta_i)).
\]
The six rows consisting of normalization and n=1…5 have determinant below −.065 in increasing phase order. Compute the two finite train responses for each mode and solve against these rows. The [receipt](price_circle.json) gives the resulting intercept 1 and five weights per train, with absolute sum below 1 excluding the intercept. No train rates or assumed populations enter the forecast.

The nearest circular phase gap exceeds .319. Age averaging multiplies each off-diagonal entry by at most \([32\sin(.319/2)]^{-8}\). Multiplying by \(\sqrt6\) bounds trace norm error from stationarity by \(\delta=5.6\,10^{-6}\) using the unit bound on the initial Hilbert–Schmidt norm. This costs at most \(2\delta\) on G and \(\delta/\sin(8\chi\,21)\) on any R. With .001 additional absolute error per rate, including any fraction of mistimed trials within that allowance, the total direct-versus-forecast uncertainty is below .0061 at exact calibration.

## A finite sign test and a stronger obstruction

For stationary input the weak train gain (scale d by x and divide the sign-correlated field by x as x tends to zero) is
\[
 1-16\chi\sum_{n=1}^{L-1}(L-n)R_n/L .
\]
Only earlier slots in the same block correlate with the current sign. The normalized triangular means of R are .177666 and −.051200 for L=2 and 8. The corresponding gains .986840 and 1.026548 already predict the reversal. Every positive measure of sine lines on \(0<\omega<\pi\) would instead give one sign, since
\[
 \sum_{n=1}^{L-1}(L-n)\sin(n\omega)
 =\frac{L\sin\omega-\sin(L\omega)}{2(1-\cos\omega)}>0.
\]

In fact **every nonuniform stationary mixture** on this background has both signs among its lines. The independent interval calculation separates all 30 directed phase differences by more than .059 modulo a turn. Each forward arc with difference in \((0,\pi)\) has sine weight \((w_i-w_j)|X_{ij}|^2\). In increasing order including wraparound, every consecutive arc is forward with squared visibility above .006. Nonnegative weights would force the six populations equal around this cycle. Even 29 exact lags suffice against an arbitrary positive measure. For each of the 15 folded frequencies, multiply \(\sin\omega\) by the squared Lagrange polynomial at that node in \(\cos\omega\). This nonnegative function combines sines through lag 29 and isolates that line's sign. No stability claim is needed for this last exact test.

Change only the offsets to (1,2,3). Interchanging lower and colour reverses every internal field, preserves F and reverses X. The first and last modes are both even, so the wraparound line is now hidden exactly. From the first mode all other visible gaps are below π, with first squared visibility above .45. This supplied mode admits positive spectral weight.

These frequencies are per matched sweep. Positive physical frequencies above π can fold with reversed sign. The data separate a history-dependent response from the common local coefficient. They provide neither a physical momentum calibration nor a lightest production threshold. An additive price per conserved stock stays invisible.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_23
.venv/bin/python -B -m "$m.price_circle"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_price_circle"
~~~
