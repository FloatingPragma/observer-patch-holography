# What the seven holders can read inside one modular return

**2a · A local test.** After return 19, holder 3 receives contacts from 7, 2 and 4. Put a phase of \(+i\) on visitor presence at 3 after the first or second contact. At return 21 the probability of a hit at 7 is .742309 or .538640. Both predictions follow from experiments performed only at the two ends of return 20. A pulse at the end gives .369618. Omitting it gives .841153.

**2b · Shared timing.** Either group of reporters reconstructs the same 16 possible cuts through a return. A cut specifies the prefix of the local contacts completed at each holder. In the 14 intermediate cases each individual electric question uses one of two times on the [calibrated modular flow](pace_clock.md). No common fractional time can move all the questions correctly at once. The timing information is local order and a choice of which records have arrived.

[Decoder and held comparisons](reach_clock.py) · [Receipt](reach_clock.json) · [Independent tests](test_reach_clock.py) · [Algebraic steps](ReachClock.lean) · [Monitored words](pace_logs.json) · [Local appointments](dial_clock.md)

## Records and apparatus

The registration is Level 202, shot 0, seed 2026120202, entry 1235, campaign 20261213-v4-r13952-01, release 20261203-electric-seams-v1. The mounted manifest SHA-256 is **da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07**. The archive supplies the guide. The observations here are simulated follow-ups on the native split action. Use the balanced exterior, initially zero active flux, one visitor at 7 and equal coherent amplitudes on the twenty neutral arrangements.

| Site | Holder | Peers in local order |
| --- | --- | --- |
| 1 | 1370901816 | 2 |
| 2 | 1370901768 | 3, 1 |
| 3 | 1370899716 | 7, 2, 4 |
| 4 | 1370899719 | 5, 3 |
| 5 | 1370899718 | 4, 6 |
| 6 | 1370899724 | 5 |
| 7 | 1370899760 | 3 |

The groups 1,3,5 and 2,4,6,7 read opposite copies of the six electric answers. They are two views of the same 4096 monitored histories. [Each group decodes](pace_track.py) one visitor position at each matched appointment from 19 through 23. The inference below receives just the undirected links and the first two positions per trial. It has no access to the layer assignment or the order in the last column.

## Six passages determine the cuts

Removing a link leaves two components of a tree. Whether the visitor lies away from 7 is the measured nonzero electric bit. At a common holder, orient both incident arms outward, taking complements where needed. A passage from arm \(A\) to a different arm \(B\) in a single return forces the exchange on \(A\) to precede the exchange on \(B\). Each link is used once. A positive count excludes the reversed order for this detector with exact site labels.

| Holder | Earlier link | Later link | Start site | Hits in the later arm / starts |
| --- | --- | --- | --- | --- |
| 2 | 23 | 12 | 3 | 86 / 650 |
| 3 | 23 | 34 | 2 | 174 / 737 |
| 3 | 37 | 23 | 7 | 328 / 1273 |
| 3 | 37 | 34 | 7 | 154 / 1273 |
| 4 | 45 | 34 | 5 | 110 / 469 |
| 5 | 45 | 56 | 4 | 195 / 745 |

Each six-digit code in the receipt chooses one answer on each of 12,23,34,37,45,56. Zero keeps the earlier endpoint's answer, one takes the later one. Link indices in the order table are zero based. The first pair of appointments rejects 48 of 64 choices by at least 110 impossible codes each. The other three pairs reject the same choices by at least 337 each. All surviving choices include the predecessors of every chosen link. Conversely any such set can be completed first by ordering disjoint exchanges. In the registered grouping the successive codes from launch of a return are 000000, 000110, 010111 and 111111.

## A measurement at a cut

Write \(Q_{he}\) for presence on the far side of incident link \(e\) from holder \(h\). The six projectors commute. Only the exchange at \(e\) can change \(Q_{he}\). Diagonal electric waits preserve every such flag. On the seven-position sector the [ten-unit reference](pace_clock.py) gives \(\sigma(X)=U^\dagger X U\) as a modular move. At any compatible cut \(S\), presence at \(h\) pulled back to the start of the return is
\[
 P_h(S)=I-\sum_{e\ni h,\,e\notin S}Q_{he}
            -\sum_{e\ni h,\,e\in S}\sigma(Q_{he}).
\]
The pending questions commute through the prefix. The completed questions commute through the suffix. Their outer components are disjoint at the cut. These identities explain why separate questions at two modular times suffice.

With sharp hits at both ends, the mixed bits identify the position that a measurement at the cut must return. Insert the sharp stop in the transition amplitude between the two hits. Every position inconsistent with an unchanged bit contributes zero. Only the one consistent position contributes, so the intervening measurement preserves this joint endpoint law. The [independent tests](test_reach_clock.py) verify the insertion identity on all 140 columns for each of the 16 cuts and seven position projectors. This inference concerns monitored endpoints. An unmeasured history is assigned no individual path.

On separate unmonitored copies the same formula uses the seven position rates at the two ends. Applying it to four intervals of the [terminal comparisons](dial_clock.json) predicts all five interior local questions per interval. Between 19 and 20 the two interior rates at 3 are .013341 and .115154. The simulation propagates the visitor separately to each contact. The maximum discrepancy is below \(10^{-11}\). For terminal probability uncertainty \(\epsilon\), at most six sites per outer arm and three arms per holder give the conservative error \(18\epsilon\). The 16 assembled cuts reuse these local readings. They do not add independent samples.

The pulse test uses the supplied phase operation. Up to overall phase,
\(\exp(i\pi P_h(S)/2)\) factors into phases \(-i\) on the outward arms. Apply the pending factors at the start and the completed factors at the end, with no intervening measurements. Compare the resulting return-21 probabilities to a direct interior pulse. All five interior bookings pass at all seven receivers within \(10^{-11}\). Moving the pulse to the end misses at least one rate by more than .027 for every booking. The rates use calculated probabilities without a claim of finite sample precision.

## Why a single clock reading cannot replace the two labels

Every proper intermediate cut contains an earlier contact and omits an adjacent later one. Let \(A,B\) denote their outward arms at the shared holder. Initially \(AB=0\). The recorded passage implies \(A\sigma(B)\ne0\). Any common modular move \(\alpha\) of a reference implementing \(\sigma\) commutes with \(\sigma\). If \(\alpha(A)=\sigma(A)\) and \(\alpha(B)=B\), injectivity contradicts
\[
 \alpha(A\sigma(B))=\sigma(A)\sigma(B)=0.
\]
The obstruction applies to every phase lift and every positive return duration. It concerns reproducing the measurement operators. Matching probabilities on one particular input is a weaker test.

The sum of the two operator errors is at least \(\|A\sigma(B)\|\) by contraction and the triangle inequality. For the neighbour \(x\) in the first arm, \(Ax=x\). Hence the passage probability \(\|\sigma(B)x\|^2\) is at most \(\|\sigma(B)A\|^2=\|A\sigma(B)\|^2\). On the registered grouping the probability is \(p^2\) or \(p^2(1-p)\) depending on whether a stay is required, using the [calibrated crossing](cell_count.md) \(p=.49999627\). Both exceed .12499. At least one operator error exceeds .1767. This bound is on the operator norm. Reversing just the relative order of 37 and 23 in a control matching eliminates the passage from 7 to the 1,2 arm.

## What the missing simultaneity means

In the stated link order the minimum-depth assignments are 323112, 323113 and 323123. The first is the registered schedule. Write \(w_e=\exp(-i\Phi_e^2/108)\) for the idle factor and \(G_e\) for the exchange including its active price. Every \(w_e\) commutes with operations on other links. Grouping a contact at layer \(j\) with its own idle factors gives \(w_e^{3-j}G_e w_e^{j-1}\). Changing the layer by \(\delta_e\) conjugates this block by \(w_e^{-\delta_e}\). Preserving the local orders changes the product only by conjugation with the diagonal \(D=\prod_e w_e^{-\delta_e}\). The same holds for corresponding local questions. The initial launch, all diagonal readings and the phase pulses commute with that change. All three assignments therefore give the same local histories. The controls change only the interleaving for this check. No global timing or proper duration for the gaps follows.

## Replay from RER

~~~sh
d=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
.venv/bin/python -B -m "$m.reach_clock" | cmp - "$d/reach_clock.json"
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true "$d/test_reach_clock.py"
(cd Lean && lake env lean -DwarningAsError=true "../$d/ReachClock.lean")
~~~
