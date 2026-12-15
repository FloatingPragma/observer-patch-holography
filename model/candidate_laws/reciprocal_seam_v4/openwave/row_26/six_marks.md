# Can the pulse be weighed by the same comparisons that give its entropy?

**Yes for a prepared pulse and a specified clock.** Two pairs of colour paths give a sign agreement and a blank rate. They determine a conserved phase current of the v4 sweep. They also predict what an observer measuring the corresponding scalar field would report. The [four-mark comparison](clock_rectangle.md) separates a pulse from a change of the central clock alone. [Which geometry changes?](mark_geometry.md) is a separate question.

[Launch probabilities](signed_marks.json) · [Simulation](signed_marks.py) · [Direct replay](test_mark_replay.py) · [Conservation and field limit](mark_limit.md) · [Moment calculation](six_marks.py) · [Results](six_marks.json) · [Exact finite inversion](SixMarks.lean)

## What C and D compare

On each [guide](../row_28/guide_current.md) the taps count two continuing writes per sweep from release. At 960 sweeps per chosen comparison unit, the taps are 1542 through 1545 on each 3088-holder path. The named time m=1/8+n/N at sweep n uses a supplied alignment across copies and N sweeps per unit. Each trial ends at one preselected stop. The physical clock rate, direction menu and coherent preparations remain inputs. These are simulations of the specified v4 sector, separate from archived sphere records.

**C compares two answers.** The two pairs share a hidden preparation sign. Their assigned sweep times refer to the taps’ own counts. Pick the two tap settings independently on each pair. A single real pulse coefficient at sweep label 8 (imaginary launch quadrature) gives agreement 33/64 at stops 7 and 9 and 1/2 elsewhere. Frozen exchange or independent launch signs give 1/2 throughout. Rotating the launch phase gives 9/16 at the centre and a tail. The earlier stop measures a prepared wave whose profile uses label 8. No observer acts backwards in time. A [28-holder replay](test_mark_replay.py) evolves the entire packet through five sweeps and projects the two local signs. Reusing the same taps across the copies changes the answer.

For the [two compact pulses](compact_current.md) read the blank frequency c on separate copies, and the agreement probability pₙ. The [sign calculation](mark_limit.md) gives positive weights dₙ=2N(2pₙ−1)/c². Sum dₙ times 1, mₙ and mₙ² for M, E and P. The same three numbers follow by polarizing the sweep current on several launch shapes. Only the required lag differences enter the prediction. The largest width and finest mesh need lags through 258, covered by the 770-sweep pilot. Each longer experiment has its own path length and stop labels in the record.

**D compares velocity correlations** on translated copies in the supplied scalar construction. For these centred pulses, the flat energy is M. On the unit de Sitter calibration the static energy is E=M/2 by the [stress calculation](compact_current.md). Shifting the pulse centre changes E at fixed M. For the translated solutions the dilation charge on the new flat release section is the release coordinate times M, since the radial momentum density vanishes there. Shifts of −1/32 and +1/32 give a ratio of 17/15. No universal time origin or conversion to physical seconds is inferred.

| Width | Sign estimate E at N=10240 | Independent finite field counts | D in the scalar limit |
|---|---:|---:|---:|
| 1/80 | 14.198613 | 14.202151 | 14.202166 |
| 1/160 | 28.375937 | 28.398849 | 28.404333 |

All entries are expectations or limits. For a uniform absolute probability error ε, known c and known support, the sign estimate of E changes by at most 4N ε Σmₙ/c². At the finest mesh ε=10⁻⁸ costs .06963 and .03522 respectively. Evaluate c at both ends of its calibration interval and propagate the resulting positive denominators separately. The smallest peak excess above chance is .00000470. No precision of this order is assumed for a physical shot experiment.

## Six clock marks and a check

Take early marks a=1,2,3 in eighths and late marks b=5,6,7 in eighths. C compares changes Y in the entropy of the central field modes in each interval. Keep the pulse in their common interior. Write y=Y/(2π). The [regional theorem and compact support calculation](compact_current.md) yield

    y(a,b) = [(a+b)E−P−abM]/(b−a) + u(a) + v(b).

Allow arbitrary additive offsets u,v in the reported scores. A change in arrival times needs [another control](clock_rectangle.md). In row order the coefficients for E are

     3   −45    42
    15     0   −15
   −18    45   −27

Errors up to ε in each normalized score cost at most 210ε. [Lean](SixMarks.lean) checks all three moments and predicts the unused middle interval including its offsets. Reweighting one sign record nine ways checks algebra only. The [finite field experiment](clock_rectangle.json) computes nine different mode measurements and checks the middle one independently. It requires access to both field quadratures.

**Scope of minimality.** For an unknown three-moment profile and unrestricted additive offsets, two early or two late marks permit a change in E hidden in the corresponding offsets, as the two ambiguity identities in Lean show. This freedom also occurs around positive combinations of three disjoint narrow pulses with distinct centres. Their moment vectors are independent by the Vandermonde determinant for translates of the same shape. On the specified three-by-three menu there are eight independent columns, three moments and five offsets. The sole null relation has coefficients (2,−5,3,−3,8,−5,1,−3,2). Adding a multiple to the displayed rule gives nine distinct zero crossings. No such rule uses fewer than eight entries. The [rational check](test_six_marks.py) also minimizes the worst-case error. Knowing the centre allows [a shorter bound](clock_rectangle.md).

## What the weighed pulse predicts

With the pulse inside the three static rims, put q=√(1−r²). The two tips (1±r)/(2q) give Yᵣ=(2π/r)[E−q(P+M/4)]. The [shell subtraction](shell_readout.md) removes P and M. For independent area gain η, the [interval test](gate_ratio.md) would imply an inward change E/(4ηr²) on its stated domain. The [oblique light run](../row_27/cone_ray.md) would have to agree.

| Source from signs at N=10240 | η times shell volume slope | η times inward correction at Inner and Outer | η times bend | η times proper excess delay |
|---|---:|---:|---:|---:|
| Wide | 5.43773 | 56.79445 and 14.19861 | 1.41145 | .13308 |
| Narrow | 10.86730 | 113.50375 and 28.37594 | 2.82079 | .26596 |

These are **conditional forecasts** in common reference units, using the finite sign estimates for the limiting pulse. Neither η nor the geometric premises were inferred from these numbers. [A real reply between adjacent taps](mark_echo.md) resolves a later change. A [selection control](../row_27/cone_selector.md) tests early arrivals. Neither identifies these contacts with physical light. A dispersing pulse with a mean rest frame supplies no catalogue mass.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
for f in signed_marks six_marks clock_rectangle; do .venv/bin/python -B -m "$m.$f" || exit 1; done
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_signed_marks" "$m.test_mark_replay" "$m.test_mark_limit" "$m.test_six_marks" "$m.test_clock_rectangle"
(cd Lean && for f in SixMarks ClockRectangle; do lake env lean -DwarningAsError=true "../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/$f.lean" || exit 1; done)
~~~
