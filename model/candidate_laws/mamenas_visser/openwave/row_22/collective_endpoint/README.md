# A collective endpoint correlation after a retained return

On the held level-202 face at ports **1, 5 and 9**, the retained forward return at sweep **48** gives joint endpoint readings above the separable trace-fidelity bound \(1/3\). The same preparations with each intermediate minority address copied give a value near 0.139. The two inputs at ports 1 and 5 are independently prepared from the archive. This establishes that the selected retained instrument generates a two-endpoint correlation on that branch. The centre-phase comparison on these and the other held faces excludes both nontrivial cube roots on every tested return word. [Protocol](DESIGN.md) · [Complete returned and refused records](records.json.gz)

## The records on the same source

The replay authenticates all 96,000 archived polarization bits at the center and its three adjoining owners. It enrols the first mixed face of each sector type at each owner at sweeps 1, 48 and 1,000. This gives 21 face and epoch panels. The third stock is the actual archived majority reference. It makes a retained out-and-back visit to an opposite-sector tester before the two tested endpoints are placed. On the selected move and plus at either visit, the local amplitude for the unknown stock and its spectator is one half. Two visits restore the original reference with probability \(1/16\) per staged start. Refused signs and stays are recorded separately. [Four-owner accession](../archive_colour_families/README.md) · [Spectator-preserving transfer](../../stock_transport/Transport.lean)

Both itineraries preserve the swap and stay alternatives inside each face booking. After all three bookings, a sector read selects the minority's return to its original address. This join uses the three public signs and the home address without any internal line selection. On the example at ports 1, 5 and 9 the sign word is \((+,-,-)\). The first basis had about 20.4 million completed forward returns in each bank of \(2^{34}\) original starts. The address-copy arm had about 47.0 million completed returns per bank.

| Four-basis trace-pair witness on the example | Computed fidelity | 99% interval across both stations |
| --- | ---: | ---: |
| Formed pair before face bookings | 1/3 | Compatible with 1/3 |
| First retained forward return | 0.337091 | [0.33618, 0.33795] |
| Return with intermediate minority addresses copied | 0.139054 | [0.13843, 0.13956] |

The four conjugate-basis equal-tag probabilities sum to \(1+3F_\Phi\). The calibrated trace projector has overlap at most \(1/3\) with any product pair by Cauchy–Schwarz, and the bound extends to mixtures. The lower fidelity bound on the untagged return exceeds it. In the address-copy control each retained path applies only a local turn and a resolved swap or stay whenever the minority participates. A same-sector booking between the two majority stocks can change their joint record while the minority factors from them. This gives a separable minority–endpoint pair after the third stock is pooled. The program independently checks the factorization of every completed copied path and keeps their separate coincidence records. [Four-basis finite detector](../../stock_transport/Transport.lean) · [Native bookings and address-copy replay](measure.py)

## Opposite centre references and three returns

Each dark port asks whether the two returned amplitudes agree after one arm is multiplied by a nontrivial cube root. Both face itineraries retain the same public signs and home selection. Separate recorded failures account for unequal completion probabilities. The table gives the smallest simultaneous 99% lower bound on the dark probability conditional on the accepted two-arm cohort.

| Prepared material | First return | Three repeated returns |
| --- | ---: | ---: |
| Formed pair and transported archive reference | 0.43900 | 0.35029 |
| Formed pair and tracial routing reference | 0.48769 | 0.40359 |
| Upper emission and its conjugate control | 0.21357 | 0.27227 |

Each real arm was tested on all 168 panel–word pairs per station. The emission and conjugate comparison used all 96 one-mark panel–word pairs per station. The real arms have zero signed imaginary contrast. The calibrated upper emission produces a signed contrast as large as **0.69514** in the computed law and its conjugate reverses the sign. Its root-referenced dark rates still exclude both scalar phases. The two matched-marginal controls give input trace fidelity \(1\) for the supplied trace pair and \(1/9\) for the tracial pair. The phase calibration with the same itinerary in both arms gives zero dark clicks against its installed phase, a dark probability \(3/4\) against the opposite phase on one lap, and a bright third return for either installation. That calibration also works with the tracial routing reference.

For real returned arrays \(u,v\), set \(S=\lVert u\rVert^2+\lVert v\rVert^2\) and \(C=\langle u,v\rangle\). Either root gives unconditional dark weight \((S+C)/4\) alongside accepted weight \(S/2\). Since \(S+2C=\lVert u+v\rVert^2\ge0\), every nonempty real returned branch gives conditional darkness at least \(1/4\). The argument covers the entire collective output and any number of repetitions with real maps and preparations, including different losses in the arms. The test for the complex emission instead uses the two separately read root references. The three-lap experiment composes each accepted itinerary three times. A few words do agree at the ordinary bright reference. None with a resolved one-lap reading implements either proposed nontrivial centre phase. [Machine-checked collective dark bound](CollectiveDark.lean) · [Finite cyclic-sector theorem](../../../../../../Lean/Screen/HolonomyInterference.lean)

OW-22 retains its local Partial grade. The next premise is whether the new endpoint correlation reaches a separately read native link on a further delivery and can be joined to an independent work record. The screened static work already measured on a different pinned pair retains its own scope.

## Replay

The receipt stores seeded draws from the finite instrument laws. The old capture supplies the actual formation records. The new comparisons add the retained bookings, copied-address control and supplied phase and fusion readers.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_22.collective_endpoint.measure
(cd Lean && lake env lean -j1 -DwarningAsError=true \
  ../model/candidate_laws/mamenas_visser/openwave/row_22/collective_endpoint/CollectiveDark.lean)
~~~
