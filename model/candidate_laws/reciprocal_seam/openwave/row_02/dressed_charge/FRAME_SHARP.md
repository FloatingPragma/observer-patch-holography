# Can the receivers weigh the surviving charge without shaping its wave?

**The observed difference is $0.24999696$ to $0.25000299$ above storage.** On a second entrance and on the two together, the same frequency measurement gives $0.249997$ to $0.250004$ and $0.499984$ to $0.500015$. These are simultaneous 99% simulation intervals, rounded outwards in the table below. The controller chooses when to transfer a single negative charge onto a sharp entrance. The [open release](FRAME_ESCAPE.md) selects the persistent line.

[Counter and inversion](frame_sharp.py) · [Direct two-charge audit](test_frame_sharp.py) · [Independent shaped preparation](FRAME_SCALE.md)

## Which readings are compared?

Use [the open arms](FRAME_ESCAPE.md) at 10–11 with exit 9 and at 154–177 with exit 179. These are replicas of Level 4, seed 2026120113 of `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Use the same stores and aligned strict charges. Compare matched releases on observer 10's clock. Prepare a control equally over early and late. All active sites and detector outputs agree between branches at preparation.

1. For early, swap each requested lower from its store to the path entrance. For late, hold. Take one c4 step on both. The electric readings change by $-9$ squared thirds per transfer, so the early branch acquires an extra $1/12$ radian per charge.
2. Run the same open release on both branches. Inspect the exits every six comparisons for 8,192 inspections. Retain the first click as a failure. The blank never clicks. Supply an ideal nondemolition comparison of exit occupancy with a common null record. Measuring which store is occupied would reveal the branch.
3. On both branches allow another $n$ comparisons of unobserved release. For late, now load the entrance. For early, hold. The following field step acts on both final words by the same unitary, preserving their overlap. Recombine the control in the two quadratures on separate copies. Every shot gives plus, minus or a detector failure.
4. On an independent neutral contact at 3972–3975 with upper and vacancy, release just the exchange and measure the position difference and signed current quadrature. Its two positions have identical electric readings. The neutral complex score is $\exp(-inh)$ for exposure $h$ per comparison. Use this score to calibrate the clock.

The early and late branches move the same stock once. The control orders this exchange relative to a common evolution. It never switches on the unknown energy in just one arm. The preparation does supply charged stocks, a choice of store, electric supports, release Hamiltonian, clock matching, controls and measurements. Effects after the strict services are predictions on replicas.

## Predicting the records

For one requested entrance let $U=\exp(-2iH)$, with $H$ measured above the all-parked reference. Let $B$ be the restriction of $U$ to the nine positions, deleting its exit row and column. Start at the first position $e$. After the no-click sequence the unnormalized vector is $w=B^{8192}e$, extended by zero at the exit. For each requested charge measure
$$
p=\|w\|^2,\qquad z_n=\exp(i/12)\langle e|\exp(-inhH)w\rangle .
$$
For two, the generators act independently because every path keeps the same net charge and the connecting fields stay unchanged. Take the products of the $p$ and $z_n$ factors. The tests independently propagate the 100-position Hamiltonian with both exits observed. For $b$ equal to the real or imaginary part of $z_n$ the unconditional probabilities are
$$
p_\pm=(1+p)/4\pm b/2,\qquad p_\mathrm{click}=(1-p)/2.
$$
The simulated score is the difference of the two counts divided by **all** trials. Clicks contribute zero. A copied path would erase the cross term.

The [integer bound](FRAME_ESCAPE.md#how-long-must-the-detector-wait) gives $p=1/5$ up to $10^{-36}$ for one and
$$
z_n=\frac{1}{5}\exp\left(i/12-i(n+49152)h/4\right)
$$
up to $10^{-18}$. Both the preparation and the final address overlap cost a factor $1/\sqrt5$. For two charges the fringe amplitude is $1/25$ and the click rate is 0.48. Starting on position 1 or doubling the exchange gain removes the resolved fringe. The test compares the propagated scores with the analytic expression to $10^{-9}$. The count inversion takes no fitted visibility or frequency as input.

## Counter performance

Use $n=0,1,2,4,\ldots,32768$ and $2^{22}$ independent trials per quadrature per delay per setting, seed 2026120114. This is a precision illustration. With simultaneous probability at least 99%, all 136 scores are within $\epsilon=\sqrt{2\log(27200)/2^{22}}$ by Hoeffding. Allow another $10^{-9}$ per score for the numerical comparison. A complex disc of radius $D=\sqrt2(\epsilon+10^{-9})$ about a reading of magnitude $r>D$ has angular radius at most $\arcsin(D/r)$. Subtract the measured zero-delay angle. Use twice the largest such radius for each delay. Require three times this difference allowance to be below $\pi$ so successive doublings unwrap uniquely. Intersect the frequency intervals at every delay. Divide by the neutral clock interval.

The first step uses the principal frequency range $(-\pi,\pi)$ radians per comparison. The stated generator puts the confined line, its double and the neutral calibration in that range. Integer delays alone cannot distinguish additional whole turns per comparison. The [clock controls](CIRCUIT.md) explain the consequence for an absolute interpretation.

| Counter | Lower | Upper |
|---|---:|---:|
| Neutral exposure per comparison | 0.33333314 | 0.33333353 |
| First entrance | 0.24999696 | 0.25000299 |
| Second entrance | 0.24999710 | 0.25000314 |
| Twice the first interval | 0.49999393 | 0.50000597 |
| Both measured together | 0.49998441 | 0.50001407 |

The held observation covers the prediction from the first alone. This checks the single activation energy on an apparatus with a second, spatially separate copy. It leaves the energy of the parked stock above a physical vacuum undetermined. No conversion to a laboratory mass enters.

~~~sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python -B -W error -m "$pkg.frame_sharp"
python -B -m pytest -q -W error model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_frame_sharp.py
~~~
