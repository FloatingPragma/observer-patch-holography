# Can a home anticipate its first departure without seeing the priority meters?

**Yes, over repeated opportunities on ordinary Thread.** At 11,852
eligible closes the home can rank its three neighbours by earlier
local measurements. The next first transfer went to the highest
ranked 3,925 times and the lowest 3,072 times. The effect reverses
with the sign of the load. The prediction uses no closing readings,
announced next appointments or other observers' meters.

The [numeric forecast](results.json) leaves unresolved whether the
last two loop impulses are necessary. This is evidence for directional
transport. It does not establish an inertial particle, a gravitational
source or a physical acceleration.

[Plan](PLAN.md) · [Full receipt checks](packet.py) · [Compact
recordings](view/hashes.json) · [Forecast](read.py) · [Tests](test_blind.py)

## 1 · Which material release?

Three existing random L3 settlements ran to consent under
[Thread](../law.py), with Collider and reverse legal service.
No new settlement or setting. The tests are retrospective. The
histories were already studied, and this plan was fixed before
the new scores. Receivers 0 and 1279 independently verify their
copies, including all active words and fields. Each origin's
reference clock advances π/(6 log 3) per write. No duration is
assigned to slot separations.

| Full archive | Active writes | Seals 0 / 1279 | Eligible | High | Low | Log evidence |
|---|---:|---:|---:|---:|---:|---:|
| [1503001](../phase/manifest.json) | 272 | 320 / 316 | 1,274 | 402 | 347 | 0.74 |
| [1513001](../confirm_view/manifest.json) | 4,518 | 4,566 / 4,562 | 8,153 | 2,727 | 2,095 | 37.10 |
| [1663001](../clock_past/fresh/view/manifest.json) | 443 | 491 / 487 | 2,425 | 796 | 630 | 7.47 |
| All in this order | | | 11,852 | 3,925 | 3,072 | 48.35 |

Take each even active close t with active successor. The home has
a double or vacancy with sign q = +1 or −1. Certify
[isolation](../first_move/README.md) with loads at t and original
ballot only. Propagate all possible outside origins across the
initially single contacts in ballot order. Each of the three
neighbours must have only this origin as a possible arrival.
At a common close keep disjoint corner meters in home order.
There were no conflicts. This certificate needs the shared history
at seal. No home needs it to calculate its local ranking.

Read the **first** outgoing change on the following write. Each
earlier partner and that partner must arrive single. An isolated
vacancy gives outgoing word 12 and a double 68. Independent pair
directions then give probabilities (4, 2, 1, 1)/8 for the three
contacts in actual priority order and a miss. The score includes
all 1,429 misses. Another transfer on this write can undo a move.

**Observer 0.** At its first eligible close in 1503001, t = 126,
home 0 holds a vacancy. The forecast puts 64 ahead of 256 and 3.
It records 12 with 64 on 127. On 1663001 at 56 it puts 3 first
and 256 last. Its first move on 57 goes to 256. Over all **19**
eligible trials at this particular home it gets four high and nine
low. The positive result pools local predictions from many homes
as a sealed comparison. No single home is claimed to have enough
of its own trials.

## 2a · A second measurement of the field that steers the launch

Use the [local instrument](../local_signal/FIELD.md) with the
orientation of the home. Denote the true central electrical reading
at the end of a write by c. The two opening readings average to
O at the next write. Their difference is independent of their
average noise. The words give signed edge gains g. The noisy ring
measurements give three kicks F. With K the signed edge by loop
matrix (two nonzero entries ±2/m per loop of length m), the
[trace identity](../../unison_loom/BALANCE.md) and supplied
Gaussian calibration give

    c_t = c_(t−1) + g_t + f_t
    O_t = c_(t−1) + ε_t                  Cov ε = 3 I
    F_t = f_t + ξ_t                       Cov ξ = W = (39/25) K Kᵀ
    C_t = c_t + ζ_t                       Cov ζ = 3 I.

Here f is the mean kick. The reader never accesses c, f or the
actual closing meter C. Conditional on initial settings, prior
closing errors through t−1 and opening contrasts through t, all
the required gains and mean kicks are fixed. In the ideal
independent-error model the remaining ε and ξ of these two writes
and ζ at t are independent. Neither opening average noise nor ring
instrument noise drives the field, appointments or stopping rule.
The fresh ranking at t+1 depends on ζ at t. Do not condition on
that order or on whether a later return occurred.

Form

    X = (O_t + O_(t−1) + g_(t−1) + F_(t−1))/2 + g_t + F_t.

The highest and lowest qX give a directional contrast with
outcomes +1 and −1. The other outcomes score zero. Log evidence
against no positive alignment is 31.34 on doubles and 14.94 on
vacancies. Omitting q gives 1.34. These are descriptive splits.

### Checking the amount

X has mean c_t and covariance V = 1.5 I + 1.25 W. The largest
eigenvalue of V on the whole chart is below 2.35. So we can
integrate ranks of q(X + η) with Gaussian covariance 3 I − V.
Averaged over the instruments X + η has precisely the distribution
of C_t. The reader integrates out η. It never generates a trajectory.
The resulting frequencies estimate the launch law without bias
over instrument errors. They are **not posterior odds given X**.

For edge i compute the two Gaussian differences against the other
edges. If H and L denote the probabilities of highest and lowest,
its smoothed probability is (2 + 2H − L)/8. Reversing q exchanges H
and L. Even their average (4 + H + L)/16 can favour some directions.
This is one way a common preference could appear in electrical
steering. The stays have probability 1/8.

Use a second contrast independent of the two windows' errors.
Take the largest minus smallest direction using q times

    O_(t−2) + F_(t−2) + g_(t−2) + g_(t−1) + g_t.

Missing terms are zero. Ties follow stable edge index. Apply this
same contrast to departures and smoothed probabilities. **Its
observed sum is 702.** This differs from the preceding 853 because
the two rankings use different instruments.

| Assumed response | Forecast sum | Log evidence against |
|---|---:|---:|
| Thread update | 578.71 | −0.78 |
| Average over the two charges at fixed field | 4.77 | 32.32 |
| Reverse the steering sign | −569.16 | 98.21 |
| Omit both recent gains | 412.71 | 3.18 |
| Omit both recent loop impulses | 710.05 | −1.61 |

Only the charge average and reversed steering cross log 1000 in
this table. The last two alternatives keep earlier readings and
their calibration. They omit terms from the two-step update.
Omitting impulses also drops the W term from V. The diagnostic
residual on a charge-independent contrast has log evidence 0.15.
No result identifies a unique field law.

### Error control

For the first test the null gives nonpositive conditional mean
alignment. For a proposed launch law the tested score is half
the observed minus half the predicted independent contrast.
Under this law its conditional mean is zero. Do not choose that
contrast by X itself. Expose earlier errors through t−2, then
the settings described above. Even t gives disjoint instrument
pairs. The preceding outcome at t−1 uses the offer contrasts
there, leaving opening averages and loop errors unused. Within
a close, retained homes have disjoint corners and release edges.
Isolation ensures no transfer elsewhere affects a first decision.
The trial list can be revealed progressively, including when
repair stops. It is unnecessary and generally invalid to condition
on all future settings or the final count.

Each bounded score s gives a nonnegative factor 1+λs. Under its
null every cumulative product for the [planned bets](PLAN.md)
has expectation at most one, including at consent by truncation
and Fatou's lemma. Average products, with both signs for residuals.
The per-test threshold 1,000 bounds the fixed procedure's false
alarm probability by 0.001 under the ideal meter assumptions.
The union bound is 0.006 for six tests. This calculation does
not correct for other experiments on the archives.

Numerically the bivariate normal integral starts from independent
marginals and integrates their joint density at the thresholds
from correlation zero to the actual correlation. The reader checks
absolute correlations ≤0.75. In complex correlation of modulus
0.97 the density is bounded by 1/(2π√(1−0.97²)), since both
reciprocal denominators 1/(1±z) have positive real part. The
Taylor remainder from degree 160 onward is bounded by this
constant times (0.75/0.97)^160/(1−0.75/0.97). Eighty-point
Gauss–Legendre is exact through degree 159. This controls truncation
in ideal arithmetic. The tests separately check floating results
by conditional one-dimensional integration.

## 2b · What is still missing?

The measured response concerns signed transfers on the contact
graph. For [released bodies and clocks](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
a weak static interpretation would need the same lapse gradient
to predict a calibrated clock difference and a charge-blind
acceleration. The [mass flux theorem](../../../../Lean/ObserverPatchHolography/EinsteinBranch/StaticMassFlux.lean)
takes the exterior reading equation as a premise. No radius,
inertial mass or time of flight was measured here. A comparison
that holds the local steering law fixed and varies a separately
measured source remains open.

## Replay

Use the [Thread environment](../REPLAY.md) from the repository
root. Compact replay checks the measured columns and receipt hashes.
Full extraction checks all three source archives against the
original manifests, journal commitments, two terminal deliveries
and agreement on every extracted column. It needs the original
1513001 and 1663001 directories. No unrecorded contacts are
reconstructed by the compact replay.

~~~sh
d=model/candidate_laws/unison_thread/blind_release
p=model.candidate_laws.unison_thread.blind_release
python -m "$p.read" | cmp - "$d/results.json"
python -m pytest -q "$d"
w=$(mktemp -d)
python -m "$p.packet" ../runs/thread-L3-1513001/confirm ../runs/thread-clock-past-166 "$w/view"
diff -rq "$d/view" "$w/view"
~~~
