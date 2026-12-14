# Can the local modular steps supply a one-percent clock shift?

**The relative gain changes by less than .0276%** for fixed conversions of the kind below, even using only single-holder repeats to read each pair. The [paired shells](paired_shells.md) at zero area offset and the [second common beat](pair_beat.md) together would require an increase above .96%. The restriction on how a wait is timed matters.

[Replay](local_gain.py) · [Readings](local_gain.json) · [Checks](test_local_gain.py)

## 2a · Read each contact on the same preparations

Use the [registered Level 4 path](shared_relays.md) 291–290–481–483–480, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These simulated trials reuse [A and B](phase_capacity.md) before any port encoding. At the first visit 291 and 290 exchange. At the second, 290 exchanges with 481 and 291 records a wait. Both take two continuing records per sweep.

On fresh copies read the odd probability p just before the chosen exchange. Alternatively a single holder measures its colour in a random common basis before and after, recording agreement with probability r. Test both ends on the first visit and 290 on the second. On both preparations all these p round to .2238760453 and all r to .6940309887.

For [the pair marginal and phase convention](pair_clock.md) the probability of identical colours before exchange is (1−p)/2. Given unlike colours the probability to change is (1−cos θ)/2, so

    4(1−r) = (1+p)(1−cos θ),
    s = log[(1−p)/(2p)],        u = θ/s.

Here u is the magnitude of the modular step. The signed flow on effects uses −u. On isolated copies of both links the two analyser rates (1+cos θ)/2 and (1+sin θ)/2 give .5 and 1. Transfer this calibration to the active links, using the short positive branch, the same exchange gate and the same coherent phase standard.

Allow ε = .000001001 absolute error per raw rate, including .000000001 numerical allowance. Thus |cos θ| ≤ 2ε and |θ−π/2| < .00000201. For the repeat route bound p by 4(1−r∓ε)/(1±2ε)−1. The gap decreases with p. The checks enclose the log by the first 16 terms of twice the atanh series at v=(1−3p)/(1+p), with tail at most 2v³³/[33(1−v²)].

| Reader | s interval | u interval | Upper bound on (max u / min u)² |
|---|---|---|---|
| Direct sign | .5500667 to .5500783 | 2.8555831 to 2.8556503 | 1.000048 |
| Repeat | .5500353 to .5501097 | 2.8554202 to 2.8558133 | 1.000276 |

The last column uses unrounded bounds. Holding the original pair references and phases fixed gives identical increments by construction. The table allows even recalculating the step from each input separately. It assumes the pair symmetry and a stationary repetition of the same trial. The error budgets specify required resolution.

## 2b · What follows if the steps time local records

Let τ be proper duration per two records divided by two at each station, and g=τ₂₉₁/τ₂₉₀. For example with the two active magnitudes a,b one might assign

    2τ₂₉₁ = c a + w,        2τ₂₉₀ = d a + e b.

Use fixed nonnegative coefficients and wait w, positive totals. More generally allow each station its own fixed nondecreasing, positively homogeneous function of its local magnitudes and fixed nonnegative inputs. Each input changes by at most a factor L=max u/min u in either direction, so monotonicity and homogeneity bound each output by the same factor. Hence 1/L² ≤ g_B/g_A ≤ L². Under the second band's static common-phase and sampling premises, the ratio of outer to inner lapse can therefore increase by a factor below 1.00224 × 1.000276 < 1.00252. The zero-offset prediction exceeds 1.0119.

**Controls.** With c=d=e=1 and w fixed at A's first magnitude, the [second harmonic](pair_clock.md) changes the two rates p to .178689 and .237705. Recomputing local magnitudes gives g≈.90963 instead of 1. Conversely, at identical active steps a=b and w_A=a, allowing w_B=1.02a alone gives g_B/g_A=1.01. The pair readings cannot exclude that choice. No contact phase fixes the duration of a wait. A preparation-dependent conversion, extra records, a different clock algebra or a highly sensitive nonlinear assignment outside this class needs its own calibration. The test supplies no independent proper time, area or gravitational shift.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.local_gain"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_local_gain"
~~~
