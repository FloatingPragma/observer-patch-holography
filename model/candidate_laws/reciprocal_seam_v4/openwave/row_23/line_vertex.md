# Can the charged lines tell which visit carries the interaction?

**One extra comparison between visits reveals a change invisible to every whole-sweep return.** On the registered four preparations, resolving each visit gives the same interaction coefficient 1/108 between every measured pair of pilot lines. The measured pilot and an independent parked price also predict a 14-count response with a full exchange inserted at count five.

[Terminal probabilities](line_vertex.json) · [Reader and experiment](line_vertex.py) · [Checks](test_line_vertex.py) · [Charged lines](join_lines.md) · [Launch and pilot](join_memory.md)

## 2a · What observer 1950 records

Keep the same Level 4 charged source, exterior compensation, coherent bookings and [two-transfer harmonic](join_memory.md). Release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. This is a simulated follow-up. Number the left holders 1951,1949,1941 by j=0,1,2. The other changing holders are 1950,1938. Use the same zero-delay normalization, with all phases relative to the packed alternative.

* In the double-transfer experiment at field f, route the first changes to 1949 and 1938. After the second transfer the **remaining left lower** is at j=2. In the single-transfer pilot at −3−f route the changes to 1941 and 1938. The **missing lower** is then at j=2. Keep both right holders waiting throughout the middle flight.
* Count continuing records including waits. Visit A on 1949–1951 then B on 1941–1949 in the enrolled order, repeating. Use fresh matched histories for stops n=0,…,6. To read position j, transpose j and 2 immediately at the stop before the usual reverse detector. Use whole exchanges including their writes, through 1 and back for the 0,2 transposition. Packed stays fixed. These transpositions, all bookings, phases and the final detector are apparatus outside the counted interval.
* At each stop and output use all eight launch phases x. Count a lower at 1950 with packed spectators outside the join, retaining failures. Take the mean weighted by x⁻³ for the double transfer or x⁻² for the pilot. The final transposition just permutes the intervening placements. The same harmonic isolation as in the launch experiment therefore applies. Divide by the complex gain measured at n=0,j=2. For the double transfer also divide by ρⁿ where ρ is the [one-count parked ratio](join_memory.json) at j=2.

This gives a column vₙ of three amplitudes per stop. No which-site measurement is made in flight. The reader assumes a common, phase-calibrated output route, matched unobserved histories and repeatable visits with exact pulse operations. The receipt stores the terminal probabilities times 10¹² with training rows in n then j order.

## Recover the two actions independently

For either bank form X=[v₀,v₂,v₄], Y=[v₁,v₃,v₅], Z=[v₂,v₄,v₆]. Under repeatability the two gates are

    A = Y X⁻¹,      B = Z Y⁻¹.

The least singular value of each input basis exceeds .269. Six counts suffice. If B is an arbitrary repeated three-position unitary, the first five counts constrain it only on span(v₁,v₃). An extra phase on its orthogonal input leaves those counts unchanged and changes the sixth. This minimality is for consecutive columns from one launcher in that class. [Three full-sweep delays](join_lines.md) had determined the visible spectral distribution on one port, a different question.

Take the nearest unitary by polar decomposition and H=i log of that unitary on the principal branch for each visit. This removes propagation including motion during the visit. The lift assumes the reference-adjusted visit generators have spectrum inside ±2.2 radians. The [registered generator](../../SPEC.md#the-local-comparison) satisfies this by the exchange norm π/2 and the corrected diagonal prices below. Counts alone cannot exclude additional complete turns.

**Result.** For both visits the double-minus-pilot matrix differs by less than 2×10⁻¹⁰ per entry from δ P₀, where Pⱼ selects placement j and δ=−arg ρ=1/6 radians per count. The sign is positive. Separately, the inferred pilot generators agree with diag(0,−s,0)+g(I−swap) on each active bond for s=(9+6f)/108 and g=π/4. These expressions are checks after inversion. Two raises of three thirds on the same cut cost 18χ more than two separate raises under a squared-price law. The common parked subtraction removes the contribution on the join. The near cut is also twice raised precisely at j=0. Thus χ=δ/18. A radian of price corresponds to six [bridge work units](../../SPEC.md) under the registered convention. No cost of preparation, switching or detector operation is inferred here.

**Remove the parked calibration as a check.** Repeat the inversion without ρ. Subtract entry (2,2) of each double-minus-pilot action times the identity. The remaining matrix still gives P₀/6 within 2×10⁻¹⁰. Any repeatable scalar phase per visit cancels in this comparison while the eigenphase lift stays on a common branch. The test includes a .21-radian reference offset. The parked reading is therefore an independent check on the second price, required to set the displayed common phase for the forecast. A phase depending on placement is a different calibration.

Diagonalize the pilot sweep alone and call its orthonormal lines wᵢ. The two successive spacings of sorted angles on this branch are .79–.91 and 1.34–1.56 radians per sweep across the four pilots. For example, the pilot at −2 has angles −.018808, .846419, 2.258426. Its j=0 weights are .328323, .459519, .212158. Merely comparing diagonal shifts would retain that variation. The independent overlap |⟨wᵢ|P₀|wⱼ⟩| exceeds .19 for every pair. The tested ratios

    ⟨wᵢ| H_double−H_pilot |wⱼ⟩ / (18 ⟨wᵢ| P₀ |wⱼ⟩)

all give 1/108 within 10⁻¹⁰ on the stored numbers. This ratio compares visit actions in the pilot basis. The frequency differences are temporal line spacings, with no identification as independent momentum transfers.

## Predict a held comparison and check charge flow

Use **only** pilot actions and the parked δ. Predict new active gates by exponentiating H_pilot+δP₀. Let U(b,a) denote the resulting flight from a to b counts. On separate copies ending at count 14 read j=2. After n=4,5,6 counts insert one of five operations in receipt order.

1. Leave the flight alone.
2. For each j apply a minus sign on a lower at j and also on a lower at 1950 in the double experiment. In the pilot sign only the lower at j. Relative to packed these three settings give I−2Pⱼ.
3. Book a full exchange on 1951–1949 with its write.

Half the unmarked amplitude minus half the signed amplitude is Cⱼ(n)=⟨2|U(14,n) Pⱼ U(n,0)|2⟩. These *complex* insertions sum to the unmarked return. The change Cⱼ(n+1)−Cⱼ(n) inserts the commutator [Pⱼ,U(n+1,n)] in place of that visit. Thus the idle placement has zero change and the active placements have opposite changes. This is a finite continuity test in an interference record. It assigns no trajectory or probability to the intermediate result.

The pilot forecast agrees with every held complex double-transfer result within 10⁻⁹. For f=−1 the exchange at count five gives .52658818−.49367986i. The continuity test also passes the following control.

**Timing ambiguity.** As a controlled change add .12 radians of price on the twice-raised near cut at the exit of A, subtract it at the exit of B. Write G=exp(−.12i P₀). The cut is idle in B, so A′=GA, B′=BG†. Every whole sweep is unchanged. Even inserting arbitrary diagonal site phases between the visits leaves every whole-sweep amplitude unchanged because they commute with G. This includes all the held sign comparisons. However the full exchange at count five becomes G† swap G in the original frame. Its measured answer is .49359285−.53373002i, a distance .05189 from the prediction. The even stops still agree. At the odd stop five the j=0 amplitude changes by more than .11. An output phase error confined to odd stops could mimic this latter change. The held exchange instead ends at an even stop. This discrimination requires its independent phase calibration. The test locates a visit-dependent change that the lines alone cannot identify.

## Resolution and scope

Allow 10⁻¹⁰ absolute error per terminal rate, including rounding. Gains exceed .062. With the [parked angular allowance](join_memory.md#precision) 3.4×10⁻⁹, the column error per entry through six counts is below e=2.4×10⁻⁸. Each three-column matrix costs ≤3e in norm. Inverting with least singular value above .26 costs at most 6e/.26 for the gate, and polar correction at most doubles this by nearest unitarity. For the log use the integral of (U−I)[I+t(U−I)]⁻¹ from zero to one. The difference of integrands sandwiches the gate difference between the two resolvents. Both true and recovered phase magnitudes below 2.2 bound each resolvent norm by 1/cos(1.1). Hence the visit-action error is below 6×10⁻⁶ per bank. Propagating fourteen pilot predictions by the unitary integral inequality, adding parked uncertainty and held detector errors, costs below .000085. This resolves the control under those assumptions.

The result tests a single fixed interaction on four prepared sectors. No running or lightest freely moving charge threshold is identified. A separate change in routing, clock calibration or the pilot's one-body dynamics could change the comparison. No physical duration in seconds or momentum ruler is supplied by the two-count sweep.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_23
.venv/bin/python -B -m "$p.line_vertex"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_line_vertex"
~~~
