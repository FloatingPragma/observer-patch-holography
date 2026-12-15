# Can the two ends separate a change of source from a change of transmission?

**Yes, locally, for four persistent exchange angles.** Through count 30, observers 152 and 153 can separate those changes from arbitrary changes in the five interior readings and in both detector gains. The result holds over the tested periodic source interval. On this guide the source changes both the wall price and the received signals. The four inferred angles stay fixed. A control with opposite changes of the two inner angles is visible even though its mean action derivative vanishes.

[Recorded comparisons](stress_response.json) · [Replay](stress_response.py) · [Checks](test_stress_response.py) · [Wall readings](five_lapse.md) · [End protocol](../row_27/five_signal.md)

## 2a · Which changes can the observers tell apart?

Use the [occupied Level 2 guide](five_chart.md) 152–288–291–290–153, indexed 0…4. Release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594`. Hold the exterior fixed. Start after 34,23 and count continuing records including waits. The repeated contacts are 12,01,34,23.

On matched copies replace one end by a uniform choice of the twelve rays in four bases and the other by an independent uniform colour. This consumes both prior end correlations. Test the sent ray at the receiver at just one chosen count. The settings may be supplied in advance. For a private message use [independent settings](../row_27/five_clock.md) and multiply the joint match frequency by four. Use the [same stops](../row_27/five_history.json) on each preparation.

| Sender | Prearrival baseline | Reconstruction | Held comparison |
|---|---:|---|---|
| 153 | 5 | 6, 10, 14, 18, 22, 26, 30 | |
| 152 | 10 | 11, 15, 19, 23, 27 | 31 |

Let x=(1,L,R,H,Q,A) contain the three incoming odd rates on 12,23,13, the ordered mean at 291 and the alternating probability. Q always refers to the [native label detector](five_reference.md), including when testing alternatives. Each sender has an unknown affine response with positive gain, fixed across its stops on each arm. Subtract that arm's prearrival frequency. Calibrate x and the two gains at the native reference from the [first seven excesses](../row_27/five_signal.md). Use those gains as units for later changes.

The [receipt](stress_response.json) uses offsets 1/32,1/8 and gains 7/8,3/5 in sender order 153,152. Each frequency list starts with both baselines then gives the stops in chronological order. Frequencies, estimated slopes and the final forecasts use trillionths. The listed half steps are unscaled. The reconstruction uses the two ends alone. It assumes one preparation distribution per arm, one gain per direction and one angle per link across all stops. Allowing a separate unknown gain per stop could absorb any sufficiently small change in a nonzero excess. The supplied preparations let us check the answer independently.

* **Source.** On the [periodic mixture](../row_27/five_history.py) vary Q by ±1/64 at fixed L=R=p, H and A. On separate untagged copies the [wall price](five_lapse.md) w=Q−2p changes by the same amount. The end rates recover unit Q slope with all other slopes below 5×10⁻⁹ in absolute value.
* **Control at fixed pressure.** Vary only A by ±1/128. The end rates recover the change in A while both Q and the four angles stay fixed to the same accuracy.
* **Changed interaction.** On the reference replace the two inner angles by π/4+t and π/4−t at every occurrence, t=±1/1024. Multiply the gains by 1+t/4 and 1−t/4. The central differences give inner angle slopes 1.000019 and −1.000018 and fractional gain slopes .250001 and −.250003. This is a supplied alternative to the native dynamics.

| Direction of the comparison | Predicted slope at 31 | Direct slope at 31 |
|---|---:|---:|
| Q | −.05381842 | −.05381842 |
| A | .02784330 | .02784330 |
| Opposed turns and gain changes | −.05846958 | −.05847028 |

The last slope includes gain variation. These are simulated frequencies and deterministic central differences. The first two comparisons are affine. The last has finite-step error.

## 1 · Why count 30 suffices over the whole source interval

Allow an independent parameter θₑ in each registered exchange exp[−iθₑ(I−Swapₑ)], constant on that link across all repetitions of an arm. A common phase has no effect on the pass probabilities. For the [permutation calculation](../row_27/five_signal.md) propagate the unnormalized numerator U using I+i Swap at θ=π/4. To differentiate with respect to θₑ, carry the previous derivative through the next turn and, whenever e acts, add i Swapₑ U with U taken **after** that turn. Polarizing the quadratic matching term on U plus and minus this derivative gives its derivative exactly. The coefficient arrays are rational. An independent 243-word calculation applies the twelve actual ray tests and checks all four derivatives.

Each centred ideal rate is a row mᵢ x at the reference angles. Its first variation in reference gain units is

    mᵢ δx + Σₑ [(∂ₑ mᵢ) x] δθₑ + (mᵢ x) δg_sender/g_sender.

Here δx₀=0. This gives an eleven-column matrix J. No L=R restriction is put on the unknown change. At the reference the first eleven rows, through count 27, are invertible. The determinant changes sign between Q₀ and Q₀−1/64, so some intermediate preparation loses first-order identifiability. The [192-bit interval check](test_stress_response.py) also verifies that the ten columns left after imposing δθ₁₂=δθ₂₃ remain independent on the first ten rows throughout the interval. Hence a hidden direction at the singular preparation must include a differential change of the inner turns.

For the first twelve or all thirteen rows write J(t)=J(0)+tD where t=Q−Q₀. Set C=(J(0)ᵀJ(0))⁻¹J(0)ᵀ. The checks give the following strict bounds on maximum absolute row sums.

| Last count | ‖C‖ | ‖CD‖ | ‖(I+tCD)⁻¹C‖ for abs(t) ≤ 1/64 |
|---|---:|---:|---:|
| 30 | 241 | 24 | 386 |
| 31 | 165 | 15 | 216 |

The last column follows by a geometric series. It bounds parameter errors per unit error in the input **slopes**, with reference calibration fixed. With calibrated gain at least 1/2 and absolute error ε on each raw frequency including its baseline, a central difference at half step h costs at most 4ε/h per slope before inversion. Calibration error and truncation error are additional.

**If L and R change equally**, add their two columns. Ten frequencies through count 26 now suffice over the entire interval, with inverse bound 3120. Nine cannot jointly determine ten independent changes. Through count 27 the bound improves to 140 and at 31 to 117. The same geometric series uses (‖C‖, ‖CD‖) below (585,52), (111,13) and (95,12) respectively. The [registered periodic inputs](../row_27/five_periodic.md) imply L=R. An altered interaction need not. Use the unrestricted comparison unless the incoming pair equality holds separately.

There is also a finite separation test. Compare any point of this source interval with a physical alternative whose largest change among the eleven parameters is δ≤10⁻⁶, measuring gains fractionally and angles in radians. The discrepancy from the linear prediction is at most 2000δ² per centred rate in reference gain units. Indeed for fixed changed input, differentiating the product without its common phase along the angular change gives first and second derivative norms ≤31δ and ≤31²δ². A pass probability therefore costs at most 2·31²δ² beyond first order. The cross term with the five changed moments costs at most 8δ² by the exact derivative rows. The gain cross term costs at most (1+62)δ² by the native moment coefficients and the first-derivative bound. Using all thirteen comparisons, some rate differs by at least δ/216−2000δ², exceeding δ/400 when δ>0. This local statement excludes neither distant angle aliases nor time-dependent response laws.

## 2b · Which strain would be measurable?

On the untagged periodic input the four active odd rates in **path** order are w,p,p,w. Thus the signed exchange derivative of the sweep action is

    ⟨iU† δU⟩ = 2w(δθ₀₁+δθ₃₄) + 2p(δθ₁₂+δθ₂₃).

This holds at the native point with common electric terms removed. Opposite inner changes cancel here, yet give a nonzero sender-153 pass slope below −.038 at count 6. The signal contains information beyond the mean action. Interpreting δθ/θ as a fractional change in exposure duration minus a fractional change in proper link length would constrain their difference only. Such a relation and its persistence during the tag probe are independent physical hypotheses.

**Even exact link lengths leave a fixed-volume ambiguity.** To see it, allow a common positive metric on the [three chart displacements](five_chart.md). The fourth displacement reverses the first. Let a=(1+1/√5)/2. With the same lengths as the chart, consider this family of proper Gram matrices for the first three displacements, |s|≤1/64,

    [ 1                  √(a²−s−s²/a)   0     ]
    [ √(a²−s−s²/a)       a               a/2+s ]
    [ 0                  a/2+s           a     ].

The first two leading minors are positive and the determinant is always (1−1/√5)/40. All four lengths and the tetrahedron 0123 volume are fixed exactly. Any angle law depending only on the link lengths and unchanged clock intervals gives identical transmissions at fixed source. Yet the central triangle 123 has area √(a²−(a/2+s)²)/2 with slope −1/(2√3) at zero. One independent **direct proper diagonal** would resolve this family. The squared ranges 152–153 and 288–290 both equal 3a+2s. The routed tag times do not supply that reading.

This family leaves the signed port chart fixed and allows the proper metric to differ from it. Identifying the port Gram matrix with the proper one would instead fix s=0 by assumption. Neither the tetrahedron nor its one face has been identified with the region of the gravitational theorem. The experiment separates an operational price from a change of the transfer law. A physical stress and proper boundary response remain open.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.stress_response
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/row_26/test_stress_response.py
~~~
