# Can two-way signal frequencies measure vacuum curvature without a horizon?

The [four-flash calculation](../aperture_distance/README.md) lets the relay move sideways. Its measured turn corrects the frequency comparison. Four such paths also allow acceleration at both tips.

For a geodesic central observer, two **distinct, qualified radial light ranges** and four reciprocal frequency transfers can determine a constant positive vacuum rate. The beacon may accelerate radially, and one unknown constant relative clock gain cancels. The comparison uses one clock at each end. It needs no common time origin or observed future horizon.

On the actual Level 202 circuit, observer 0 and its beacon record a different result. With the **same two owners and clock settings**, changing which pair of enrolled mouths carries the mark changes the round trip from two to six field updates. The two-way spectral comparison remains consistent with unity at both epochs. Two different first responses on these mouths cannot both be the unique prompt direct radial light return between the same fixed worldlines at one common launch. This native control tests the assignment of the optical instrument. [Signed records, three repeated round trips and count banks](readings.json)

## The native comparison

Observer 0 is 1597151118 and the beacon is 1597151106. Two releases of the same Level 202 preparation, radii 3,000 and 7,904, agree on the enrolled central chart. Their run-manifest SHA-256 digests are 4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47 and c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac. Every enrolled port on both owners belongs to the same three-hexagon component for free face circulation. [Surveyed component](../central_capacity/README.md)

A full native material exchange opens the outgoing electric mark. The beacon reads its signed seam changes against a matched parked reference and exchanges its local stock when it first detects the incoming mark. Observer 0 detects the reply against the independently calibrated outgoing tail. On the repeated train, each reader subtracts the tails of its own previous marks and bookings. Only the sender receives its launch schedule. Gauss readings are balanced in the preparations.

| Recorded quantity | Shared-face mouths | Opposite end mouths |
|---|---:|---:|
| Private peer of observer 0 | 1597151113 | 1597151119 |
| Private peer of the beacon | 1597150785 | 1597151107 |
| First signed increment at the beacon and on reply | 1/9 | 1/729 |
| Beacon detection after launches at 0, 23, 49 | 1, 24, 50 | 3, 26, 52 |
| Central return for the same three marks | 2, 25, 51 | 6, 29, 55 |
| First half-return on observer 0's material hand, radians | 0.71593–0.73260 | 2.16228–2.17895 |

With the middle launch omitted the middle reply disappears, and the last remaining reception carries the correct reversed stock-exchange sign. Deferring the short-arm reply by one booking extends its round trip to three. These labels count field comparisons. Each station separately dates its phase with a commissioned local port-zero hand on matched copies, one standard pulse per field update. Independent marks and both matched field comparisons are necessary to distinguish a reply from the source’s ringing tail.

Three normal modes ring on this component. A five-increment filter projected from its independently surveyed face incidence removes two modes. Each private mouth independently measures the nonzero retained mode's adjacent-sample sum divided by its centre sample. All eight checks per mouth pair give $2\cos\theta=4/3$ over the outgoing and reply spectra and two epochs. Thus their per-appointment frequencies cancel in the transfer ratios. The *measured hand durations* in the separate windows convert them to frequencies in each station's local radians. There are two local phases, three independent pairs of hand preparations, $2^{23}$ copies per quadrature and a joint 99% Hoeffding envelope for every sampled phase. The data contain all counts. These frequencies describe the enrolled electric line; identification with a propagating light carrier needs independent evidence. [Exact field and clock reader](measure.py)

## The physical implication and its controls

Let $x=(r-s)/2$ be the radar half-time measured by the centre between proper emission $s$ and reception $r$, in units $c=1$. On a constant-curvature de Sitter radial patch its static lapse is $N=\mathrm{sech}(Hx)$. This follows by integrating $dx=dR/(1-H^2R^2)$ from the centre in static areal radius $R$. For frequency use the measured scalar $-u\cdot k$ with observer four-velocity $u$ and photon momentum $k$. Let $g$ convert beacon raw clock units to proper time relative to the central hand. Resolve a single prompt reflection and measure the received-to-emitted frequency on both legs, $q_o$ outbound and $q_i$ inbound. For radial beacon velocity $v$ relative to the local static frame, put $d=\sqrt{(1-v)/(1+v)}$. Conservation of the photon Killing energy and the local Doppler factors give, at the same reflection,
```text
q_o = g d / N       q_i = d N / g       Q = q_o/q_i = g² cosh²(Hx).
```
Thus different radial velocities, including a radially accelerating beacon, drop out without fitting a trajectory. For two qualified ranges $0\le x_1<x_2$ on one common proper-hand calibration,
$$F=Q_2/Q_1=[\cosh(Hx_2)/\cosh(Hx_1)]^2.$$
This runs continuously from 1 to infinity as $H$ runs from zero to infinity. Its logarithmic derivative is $2[x_2\tanh(Hx_2)-x_1\tanh(Hx_1)]>0$ for $H>0$. Perfect $F>1$ therefore identifies a unique positive rate. On an independently established vacuum Einstein branch this gives $\Lambda=3H^2/c^2$ in absolute units once the central clock is calibrated. The same apparatus with constant $g$ predicts $d\log Q/dt=2H\tanh(Hx)\,dx/dt$ on a differentiable radial trajectory. [Lean proof of cancellation and strict increase](ReciprocalFrequency.lean) · [de Sitter metric about a geodesic observer](https://arxiv.org/abs/0912.2779)

The native long/short $F$ intervals are **[0.98822, 1.01125]** at the first epoch and **[0.98870, 1.01174]** on the held second pair of windows. The within-arm epoch ratios also include unity. If the two readings were qualified distinct radial ranges with their finite-window transfers valid at the reflections, the first epoch would exclude all $H\ge0.05203$ per central radian, and the second all $H\ge0.05315$. Interval arithmetic uses the shortest allowed long radius, the longest allowed short radius, and the greatest allowed $F$. If each finite-window transfer may additionally differ by 0.001 in log-frequency from its reflection value, widen the upper $F$ by $\exp(0.004)$. The corresponding conservative thresholds are **0.06066** and **0.06162**. Neither interpretation excludes zero. These are apparatus sensitivity bounds under the specified interpretation. Observer 0 and the beacon occupy the same hardware in both arms.

Three controls show why the qualifying premises matter:

- **Wrong gain.** Halving only the long-arm beacon’s material duty leaves the field unchanged and gives $F$ between 3.94176 and 4.05686 in the first epoch. A gain common to both arms would cancel.
- **Unmeasured transverse motion.** The general transfer quotient contains a further factor $1+\gamma^2 v_\perp^2$. An exact radial control at $H=\log2$, $x_1=1$, $x_2=2$, gain $7/5$ and Doppler factors $1/2,2$ gives $F=289/100$. Flat space with a transverse speed squared $189/289$ on the long arm gives the same $F$. A radial guide or independent astrometry discharges this ambiguity.
- **Frequency at a reflection versus a later spectral window.** In appointment units consider the smooth clock $f(t)=t+\sin(2\pi t)\sin^2[\pi(t-1)/4]/(8\pi)$. Every integer timestamp is unchanged. Its derivative is at least $23/32$, with $f'(1)=1$ and $f'(3)=5/4$. Therefore exact sampled timestamps can agree while the instantaneous gain-squared ratio differs by $25/16$ at the two first reflections. On the commissioned fixed free field and fixed-duty material hand the single-frequency response is stationary. Transferring that property to physical frequencies at the same reflection, particularly for an accelerating or time-variable emitter, is a separate calibration.

## Standing and falsifier

Level 202 remains fixed. The existing conditional screen theorem gives $\Lambda=12\pi/A_{202}\simeq1.07082\times10^{-52}\,\mathrm m^{-2}$ if the calibrated proper area $A_{202}$ belongs to this observer's round vacuum horizon. This experiment supplies a possible horizon-free **test** of that value and an exact native discriminator for two competing signal assignments. Freeze $H_{202}=c\sqrt{\Lambda/3}$, independently establish two physical radial ranges, stable clocks, common reflection frequencies and the vacuum branch, then compare the recorded $F$ with the boxed prediction above. A resolved discrepancy falsifies that attachment on this domain. The physical range, finite-window, radial, proper-clock and vacuum identifications on these records remain open. No fitted positive rate or full row is claimed. [Fixed-screen antecedent](../CLOSEOUT_20261206.md) · [Official static criterion and M10 standing](https://github.com/openwave-labs/openwave/blob/8cae586823180873e1b22099b3c0cb3d71058a59/MODELS.md#simplest-test-per-criterion)

```sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.reciprocal_frequency.measure
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B -m "$m"
archive='/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations'
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B -m "$m" --archive "$archive"
cd Lean
lake env lean -j 1 ../model/candidate_laws/reciprocal_seam/openwave/row_28/reciprocal_frequency/ReciprocalFrequency.lean
```
