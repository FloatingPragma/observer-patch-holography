# Two stationary readings at the same neutral exchange value

**One free sweep against a reference prepares two ensembles with different conserved duration responses.** For the symmetric neutral preparation, holders recover 10.179918 and 9.902770 radians per four counts on the same guide. The separation exceeds .27714. Every reading covered by the [endpoint theorem](../row_13/sweep_cuts.md) agrees on these two ensembles. Their duration response therefore tests a part of the interaction that such a reading misses.

[Predicted joint rates](stationary.json) · [Calculation](stationary.py) · [Independent checks](test_stationary.py) · [Trace derivation and enclosure](residual.md) · [Limits on converting phases](mass_order.md)

## Prepare and record two answers

Use the [same mobile inventory](../row_13/escape.md#one-launch-and-one-release), Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The measurements here are predictions on the recorded wiring. Use fresh preparations, fixed zero exterior and parked faces. Holders from 1557806156 to 1557806862 compare aligned continuing counts including waits. Four counts make a sweep U. Each trial ends at its selected comparison.

1. Uniformly choose one of the 13,860 charge layouts. Randomize the signed colour tensor by an independent uniform permutation of the six positive ranks. Its five-dimensional orbit has scalar commutant, so this gives the normalized identity there. Keep the two uppers and two vacancies in an equal **coherent** sum over their six possible orders on the four neutral seats. They have identical link writes. This prepares the normalized identity within [K = 1](companion_shift.md), of dimension 69,300. The other settings below use the normalized identity on the indicated K space. The choice and apparatus are supplied.
2. Split the comparison into a coherent bypass and one free sweep. Give the released arm a relative phase z = −i. Recombine and record which port, s = + or −. Keep both answers. No unattended record may distinguish the two arms before recombination. The preparation, including any delay of the bypass, lies outside the subsequent test sweep.
3. Following either answer, wait any whole number of sweeps. Choose a terminal test independently. With probability (244/27)/R select one of the four visits uniformly. Just before it, read all eleven electric cuts and let Q be their squared sum. Score yes with probability Q/244. Otherwise pick one of the eleven bonds uniformly. Just before its visit read the odd sign of the registered exchange, including the link write. Odd scores yes. Here R = 244/27 + 11π/2. Enumerating charge layouts gives 12 ≤ Q ≤ 244.
4. Report port and yes or no on every attempt. The duration response in port s is R times its conditional yes probability. Equivalently record the raw Q and sign averages in their respective settings. Only one terminal comparison is made on each copy.

The two records have the following joint distribution at K = 1 and z = −i.

| Port | Joint yes | Joint no | Electric contribution | Mean odd probability | Duration response |
|---|---:|---:|---:|---:|---:|
| + | .193925 | .307384 | 1.932381 | .477322 | 10.179918 |
| − | .187660 | .311031 | 1.919436 | .462032 | 9.902770 |

The electric and exchange measurements are on separate copies. The penultimate column contributes 11π/2 times its value. Most of the difference in this experiment comes from the exchange signs. No per-stock mass is inserted.

## Why a finite trial reads the conserved part

Write D for the **sum** of the four pre-visit generators pulled back to the launch, in radians per sweep. Equivalently D = iU† ∂U/∂d for a common scaling d of the visit durations evaluated at one. The probability procedure measures its mean divided by R, by linearity. No duration is varied. Write P for D restricted to its equal-sweep-phase blocks, including the full degeneracies. This is the [unique conserved reading matching D on every stationary preparation](../consensus/lapse.md#the-finite-action-and-a-conserved-part-of-its-derivative), using sums here. The [localized control](mass_order.md#can-the-price-of-extending-a-visit-choose-the-branch) shows why the stationary premise matters.

For the chosen K sector of dimension n write τ for trace divided by n. On the randomized input the port map (I+s zU)/2 gives the unnormalized ensemble (I+s Re(zU))/(2n). It commutes with U. Thus each port gives exactly the same mean for D and P and retains it at any chosen later sweep boundary. Define

    a = Re(z τ(U)),       b = Re(z τ(DU)),       d₀ = τ(D) = 52/27 + π(34/3−K)/4.
    Pr(s) = (1+s a)/2,    Pr(s,yes) = (d₀+s b)/(2R).
    mean(+) − mean(−) = 2(b−d₀a)/(1−a²).

The [trace calculation](residual.md) supplies both moments. For the electric part cycle each pre-visit Q to the front of its own sweep order in the trace. A return to the same charge layout forces zero net transfer across every cut since each edge acts just once. On each contributing term the same Q therefore occurs at all four visits. Its total factor is Q/27. The remaining contribution is the exchange mean. This is a trace identity for stationary inputs. Electric readings need not stay fixed on a free flight.

Each conditional mean lies between the least and greatest eigenvalue of P within the same K sector. In particular its minimum at K = 1 is below 9.90278. The [charge-randomized calibration](companion_shift.md) gives 10.041707 throughout this sector. A polynomial in K cannot give the two different readings. Since P is conserved, the [one-endpoint result](../row_13/sweep_cuts.md) excludes a joint measurement of P and even the sharp positive-charge question at either end on the full inventory. This argument uses ensemble means, with no claim to read a spectral value of P on a single trial.

## Controls and resolution

* **Keep the setting fixed across K.** At z = (1−i)/√2 the differences are .230048, .260917 and .251359 for K = 0, 1/3 and 1 respectively. The [trace checks](residual.md) and the numerical checks with other four-layer calendars concern a complete return. They do not establish unchanged position probabilities on other calendars.
* **Erase the phase.** Randomly reverse z with probability one half without retaining the choice. The ports are now equivalent. Each reads d₀. An unread copy of the arm gives the same result. All local contact prices stay fixed.
* **Use the joint frequencies directly.** Subtract (d₀/R) times the port imbalance from the difference of the two joint yes rates. This gives (b−d₀a)/R above .00436 on all four settings and zero on the erased control. At absolute error ε on each of the four joint frequencies the coefficient magnitudes sum to two, hence the error is at most 2ε. Errors of .001 per frequency still separate the two experiments. This is a sensitivity requirement including preparation and calibration. The displayed values use computed probabilities.

The ensemble carries the whole signed inventory, and the symmetric inputs were randomized deliberately. No comparison here identifies the energy of one localized nine, subtracts its companion or calibrates a rest mass in MeV. The same experiment on an identified moving body would need its own stationary preparation or a bound relating the observed finite-time response to P.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_15
.venv/bin/python -B -W error -m "$m.stationary" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_stationary"
~~~
