# What can each receiver predict about gravity?

Homes 0 and 319 recover a nonzero electric signal from each of
the eight quiet Shuttle histories and each of the eight Spindle
histories. **If a conformal scalar on a regular ball accounts for
those readings, with the Robin wall and Einstein constraint
below, a specific optical response follows.** A fixed geometry
with a responding medium also admits these electric records.
The experiment leaves the choice open.

[Plan](PLAN.md) · [Reader](read.py) · [All limits](bounds.json) ·
[Tests](test_optics.py) · [Receipts](../sample/receipts.json)

## 2a · What the receivers measure

Use the [complete deliveries](../records.py). Both receivers
verify identical active histories. Count each sphere once.
One step is a local active write, with modular interval
$\pi/(6\log 3)$ on the supplied reference. Match origin labels
by the common alignment. Use the opening immediately following
each write except the last. There are 639 cuts on Shuttle and
539 on Spindle. Each history gets its own prediction.

The [priority rule](../law.py) uses previous closing reports.
Averaging those reports into the detector would allow their
errors to influence which cuts are present. Instead read
$O=(lo+hi)/2$ at each opening and project onto degrees one
and two with the [oriented incidence basis](../../unison_loom/relativity.py).
The initial opening tests zero. The powers from a second
singular value decomposition agree within $3\times10^{-15}$
relative to one plus the score.

Under the specified independent Gaussian instrument, the
opening error in each orthonormal mode has variance 3. It is
independent of the opening contrast, which determines the turn
and fair winner. The loop report errors enter neither repairs
nor stopping. Within each policy, conditioning on the initial
preparation, contrasts and closing noises therefore fixes the
current, true signal and stop while preserving both detectors'
noise laws. This argument concerns the ideal instrument.
The two policies share random draws.

Read the signed current $J$ from the lower home's change on
each posted contact. Verify both receipts in the actual order.
Project it like $O$. Form $Z$ from the oriented loop reports
$(2\,rate_1-3\,rate_3)/5$ in the corresponding vertex modes
with zero-based channel numbering. In a mode of incidence
frequency $k$, the [central update](../../unison_loom/connection.py)
predicts a change $J-hk Z$ in the means, with $h=1/3$.
Writing $3\alpha$ for the loop noise variance, the measured
residual has diagonal variance $3(2+\alpha h^2k^2)$ and adjacent
covariance $-3$. The sine transform diagonalizes this matrix.

* Initial blank and full change check pass on every history.
  Omitting the loop fails on six Shuttle and five Spindle
  histories. Omitting the current passes the residual norm
  check on all sixteen.
* A separate exploratory test resolves the signed current.
  Fit one coefficient on $J$ in the same covariance. Its
  intervals include one on every history and exclude zero
  on seven Shuttle and six Spindle histories. The exceptions
  are Shuttle 116093 and Spindle 114093 and 120093. This
  checks the current entering the electric update. Testing
  the reverse influence requires a [pulse](../PLAN.md).

For each degree $\ell$, collect the $n$ following openings in
$y$ with means $\mu$. Estimate $p_\ell=\|\mu\|^2/n$ using
[noncentral chi-square inversion](../../unison_spindle/wall_balance/power.py)
on $\|y\|^2/3$, with $n(2\ell+1)$ degrees of freedom and
noncentrality $np_\ell/3$. This alone gives a positive floor
on seven Shuttle and six Spindle histories.

For a second limit use the cumulative sum of $J-hkZ$ from
the first write, normalized to unit length $w$. Conditional
also on the loop readings, $w$ is fixed independently of
the opening noise. Hence $w\cdot y$ has variance 3 and
$|w\cdot\mu|\le\sqrt{np_\ell}$. For upper normal quantile $z$
at the reserved tail, the second floor is
$\max(0,|w\cdot y|-\sqrt{3}z)^2/n$. It needs no assumption
that the direction is accurate. Take the larger floor
per degree. This resolves the three remaining histories.

The [plan](PLAN.md) assigns $0.01/256$ per tail for simultaneous
99% coverage of the primary family by a union bound. The
follow-up coefficient intervals use their own 99% family
with tail $0.01/32$. This is a comparison on reused starts.
No independence between policies or between the two limits
is required.

## 2b · What the optical prediction assumes

Assume a regular unit ball around a flat reference and the
[calibration](../../unison_spindle/regular_ball/WAVE.md)
with wall time 5.37960413 per write, $\beta=0.362643872$,
and gains $B_1=4.45547$, $B_2=7.16887$. Time conversion,
angular layout, sampled wave branch and the identification
of a single classical conformal scalar as the entire source
are supplied. The two degrees are angular bands of one signal.

Let $K$ be half the ball integral of squared time derivative
plus squared gradient and $F$ the surface integral of
$\phi\,\partial_r\phi$. With $\mathcal H=\int H^2\,dA$ for
mean curvature $H$, the [linearized constraint](../../unison_spindle/regular_ball/GRAVITY.md#test-the-first-closing-of-the-old-solution)
gives $-\mathcal H'=4(K-F/3)$. The prime varies the positive
coupling at zero on fixed labels. It does not measure expansion
over time.

For each degree let $S_\ell$ be the squared wall value of
the normalized first Robin mode and $p_\ell^-$ the receiver's
power floor. The [radial inequalities](../../unison_spindle/regular_ball/OPTICS.md)
and [finite algebra](../../unison_spindle/regular_ball/Optics.lean)
allow wall readings, unit-normalized radial averages and their
convex mixtures. Define

$$
L(a)=\sum_{\ell=1,2}\frac{(\ell+a) S_\ell}{2B_\ell^2}\,p_\ell^- .
$$

With $\partial_r\phi=-\beta\phi$ on **all** components at
the cuts, the mean of $-\mathcal H'$ is at least
$D=4L(2\beta/3)$. Without that wall condition the mean of
$-\mathcal H'+4F/3$ is at least $4L(0)$. A separate bound
$\overline F<F_* = 3L(0)$ would suffice for the sign.
Table entries round down in the supplied units.

| L2 start | Shuttle cuts | Shuttle D | Shuttle F* | Spindle cuts | Spindle D | Spindle F* |
|---|---:|---:|---:|---:|---:|---:|
| 114093 | 39 | 0.02846 | 0.01718 | 18 | 0.03229 | 0.01950 |
| 115093 | 67 | 0.67903 | 0.41737 | 96 | 0.93233 | 0.61018 |
| 116093 | 28 | 0.16368 | 0.09886 | 23 | 0.37858 | 0.25331 |
| 117093 | 91 | 0.10579 | 0.06466 | 43 | 0.36295 | 0.21921 |
| 118093 | 108 | 0.30734 | 0.18562 | 99 | 0.60412 | 0.37912 |
| 119093 | 169 | 1.52345 | 0.98096 | 171 | 2.90054 | 1.83717 |
| 120093 | 75 | 0.21762 | 0.14190 | 32 | 0.79326 | 0.49634 |
| 121093 | 62 | 1.28140 | 0.84396 | 57 | 1.13841 | 0.76158 |

The sign can reverse. On each sampled cut a smooth additional
monopole $z[r^2+3(u-u_a)^2]$ leaves both bands unchanged and
adds $-4z^2/15$ per solid angle to $K-F/3$. The
[wave construction](../../unison_spindle/regular_ball/WAVE.md#from-a-cut-to-a-smooth-interior)
allows this profile near each sample with changed boundary drive.
This is a mathematical ambiguity in the two measured bands.

A discriminating measurement would compare beam areas and
both null expansions on these same cuts against independent
clock and free-probe records, varying the source and checking
whether distinct probes infer the same geometry. The
[entropy route](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L3631)
also needs fixed-volume [stationarity](../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean),
a calibrated area survey and compatible conserved stress in ten
frames. These histories leave that link open. The optical
floor alone establishes neither a particle nor physical gravity.

## Replay from the repository root

~~~sh
python -m model.candidate_laws.unison_shuttle.optics.read
python -m pytest -q model/candidate_laws/unison_shuttle/optics
~~~
