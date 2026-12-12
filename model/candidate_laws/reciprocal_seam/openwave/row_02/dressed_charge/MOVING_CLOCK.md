# A phase comparison that follows the charge

At **5017 and 5019**, a transfer of charge dates a moving phase comparison on a 66-site guide. The slowest phase gradient gives a candidate rest frequency of **0.041687**. The next two give **0.158149** and **0.546156**. A common relativistic clock fails on these three preparations. The clock here is a relative phase between two charged propagation modes. It does not measure an absolute frequency of either mode.

[Readout and seeded counts](moving_clock.py) · [Independent open propagation and controls](test_moving_clock.py) · [Measured band edge](BAND_EDGE.md)

## Two signals on the same path

Use the [registered 66-site tree](ALTERNATING_SOURCE.md) on replicas of `20261203-electric-seams-v1`, Level 4, seed 2026120113. The Level 4 manifest SHA-256 is `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The journal identifies the 2661–2663 entrance. Accept both collars and route the one lower to 2661 in either order. Keep the 65 internal exchanges, the parked branch returns and the signed electric writes. All other mobile sites hold uppers. The total inventories and the static supplier costs agree between arms. Count $n$ matched comparisons on 5017's continuing clock, $t=n/3$ by the [neutral calibration](CURRENT.md). The launch, coherent controls, compensation of loading phases and simultaneous release are supplied. The readouts below are calculated on replicas.

For $r=1,11,22$ launch both signs $s=\pm1$ of the carrier $k_s=\pi/2+sp$, $p=\pi r/66$. Site $j$ has amplitude $e^{ik_sj}/\sqrt{33}$ times the even or odd entry of a unit vector. The matching field belongs to each alternative. Away from the ends, removing one common scalar, the two entries evolve by
$$
H_s=\begin{pmatrix}M&sg\\sg&-M\end{pmatrix},\qquad
g=J\sin p,\qquad E=\sqrt{M^2+g^2}.
$$
The [cuts](ALTERNATING_SOURCE.md) predict $M=1/24$. The ray calibration uses no value of $M$.

1. Launch the even entry alone. At nine comparisons retain the pair at indices 32 and 33. On separate trials read the conditional odd fraction $P$ and the plus fraction minus $1/2$ for the equal superposition on that bond with the known carrier phase removed. Call the latter $Q$. Use a dressed swap to compare the two field words coherently. If the demodulated entries are $a,b$, then $Q=\Re(a^*b)$ for normalized entries. Evolution gives
   $$
   (P,Q)=\frac{\sin^2(3E)}{E^2}(g^2,sMg).
   $$
   Set $\theta_s=\tfrac12\operatorname{atan2}(P,Q)$ and prepare $(\cos\theta_s,\sin\theta_s)$. The two results are $(c,d)$ and $(d,c)$ at frequencies $+E,-E$ with $2cd=g/E$. A vanishing rotation cannot calibrate this pair.
2. On fresh launches of **each** ray, measure the probability of finding the lower to the right of cut 32 at zero and twelve comparisons. That bank gains one negative unit per net rightward crossing. Multiply the probability difference by $66/4$ to get the velocity $v_s$. Indeed the incident density averages $1/66$ per site and the current across the cut is $J\Im(\psi_{32}^*\psi_{33})=2Jcd\cos p/66$. Continuity gives the bank comparison. Check agreement of the rays and average their readings. The result uses neither a momentum convention nor the exchange gain as an input to the detector.
3. On other copies prepare the two rays coherently, with an equal control qubit marking the alternatives. At each delay $n=0,\ldots,12$ and each site 32 through 37, read control $X$ and minus $Y$ on separate trials conditional on the lower at that site. The common final position fixes the same field on both arms. Thus
   $$
   z_j(t)=\frac{2\psi_+(j,t)\psi_-^*(j,t)}{|\psi_+(j,t)|^2+|\psi_-(j,t)|^2}
         =2cd\,e^{2i(pj-Et)} .
   $$
   A record distinguishing the two routes before this readout would erase the phase.

## Comparing moving and stationary readings

Measure $p$ from half the adjacent phase at launch and $E$ from minus half the phase rate at 5017. Independently follow the recorded current using the phase at $32+\lfloor vt\rfloor$ at each comparison. Interpolate the last phase towards the next site by the fractional part of $4v$. Sum principal increments and divide by $-8$ to read $\Omega$. This is a sequence of local detections compared across replicas. No internal clock bound to a localized electron has been assumed.

The measured spatial phase identifies $p$ modulo $\pi$. The prepared interval $0<p\le\pi/3$ selects the branch. Each clock increment is $-2E/3$ plus zero or $2p$, of magnitude below 2.10 for these releases. The reader rejects turns of magnitude 2.5 or greater. Linear interpolation is exact for the interior phase law, which gives $\Omega=E-pv$.

If the two modes measured opposite energies and momenta relative to the same centre on a relativistic shell, $v=C^2p/E$ and $E^2=E_0^2+C^2p^2$. Thus **$E_0^2=E\Omega$ and $C^2=Ev/p$** must each agree across the preparations. Neither quantity uses a fitted speed. Here $v=J^2\sin p\cos p/E$ and
$$
E\Omega=M^2+J^2\sin p(\sin p-p\cos p),\qquad
Ev/p=J^2\sin(2p)/(2p).
$$
The first correction is positive and increasing on $0<p<\pi/2$. This gives the failure independently of the numerical propagation. Rescaling every pitch or every clock equally cannot make the readings constant.

| $J$ | $r$ | Bank velocity | Fixed $E$ | Moving $\Omega$ | $\sqrt{E\Omega}$ | $Ev/p$ | Sampled $\sqrt{E\Omega}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1 | 0.751470 | 0.063247 | 0.027477 | 0.041687 | 0.998490 | 0.041638 |
| 1 | 11 | 0.863034 | 0.501733 | 0.049850 | 0.158149 | 0.826993 | 0.158029 |
| 1 | 22 | 0.499422 | 0.867027 | 0.344033 | 0.546156 | 0.413497 | 0.546118 |
| 1/2 | 1 | 0.247643 | 0.047980 | 0.036193 | 0.041672 | 0.249623 | 0.041666 |
| 1/2 | 11 | 0.427121 | 0.253448 | 0.029808 | 0.086919 | 0.206748 | 0.086825 |
| 1/2 | 22 | 0.248851 | 0.435013 | 0.174417 | 0.275452 | 0.103374 | 0.275562 |

The half-gain trial changes the charged exchange symmetrically and retains the calibration clock, routing, charge shifts and shutters. The lowest-gradient agreement with the band edge survives this control. The faster comparisons resolve the difference. Common momentum and energy offsets cancel out of the fringes. The comparison allows a different particle identification or a different relation between phase and mechanical momentum.

## Finite aperture and counts

The code propagates all 66 sites with both end corrections. To bound the interior formulas, restrict the infinite plane solution to this path. Its residual is at the two ends from the missing hop and the end diagonal, with sum of absolute amplitudes at most $\sqrt{2/33}$ by the normalized two entries. In the interaction picture of the diagonal the hopping norm is at most one. A matrix element from an end to any sampled site takes at least 28 hops. Integrating the ordered expansion through time four bounds the amplitude error after rescaling by $\sqrt{33}$ by
$$
4\sqrt{2}\,\frac{4^{28}}{28!}\frac{1}{1-4/29}<1.6\cdot10^{-12}.
$$
This also controls the cut current at every intermediate time. The bank detector counts all sites, including both ends.

The simulated readout uses seed 50175019 and $2^{32}$ **accepted** inputs for each of 984 binary settings. It draws failure totals separately by the negative binomial law. These large counts are a precision example. A union bound with Hoeffding's inequality puts all frequencies within $0.00004$ simultaneously with probability above 99%, including conditional trials after calibration.

* The six panels have $\|(P,Q)\|>0.01$ and $cd>0.247$. Each fitted angle errs by at most $\tfrac12\arcsin(\sqrt2(0.00004+10^{-10})/0.01)<0.00284$ including the end allowance. Unitary rotation preserves the interior vector error. The velocity error is below $2(0.00284)+33(0.00004)<0.0071$.
* For $a=0.00284$, the rescaled amplitude product changes by at most $2a+a^2$. The conditional visibility stays above 0.47. The phase error is at most $\arcsin((2a+a^2)/0.247)+\arcsin(2\sqrt2(0.00004)/0.47)<0.024$. Successive phase errors telescope on the resolved branch.
* Consequently errors in $p,E,\Omega$ are below $0.024,0.006,0.014$ respectively, including $p$ times the track velocity error in $\Omega$. Applying these intervals to the sampled products separates the first and last rest readings and the last two speed readings at each gain. Resolved agreement instead would contradict this prediction.

~~~sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python -B -O -W error -m "$pkg.moving_clock"
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_moving_clock.py
~~~
