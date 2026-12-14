# Can an observer make the two sources from a single localized colour?

**Yes, with a supplied phase apparatus.** Start a distinguishable colour at 290 or 481 and run the same five exchange layers and the same distribution of pulses. Every holder then sees that colour one time in six on either preparation, at every undisturbed stop. On separate trials observer 288 compares two local phase settings five counts later. The difference of hit rates is **−1/48 or +1/48**. Writing down the side after the first exchange destroys this distinction.

[Pulse calculation and detector bounds](central_record.py) · [Receipt](central_record.json) · [Native tests](test_central_record.py) · [Finite algebra](CentralRecord.lean) · [Phase calibration](phase_source.md) · [Remote comparison](../row_27/echo_depth.md)

## 2a · An exact preparation with identical settings on both arms

Use the [six-holder guide](six_radii.md) with its fixed exterior, release `20261203-electric-seams-v1`, Level 4 seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. This is a simulated follow-up. Index 288–291–290–481–483–480 by 0 through 5. Everyone counts their own continuing release records including waits. Paused preparation slots have a separate supplied alignment. The exchanges use the registered half turn, with the common electric phase removed. The preparation also uses the [signed port](../row_27/port_pulse.md), isolated addresses, holds, a choice of enrolment and shared random settings. Applying the signed readout pulse to all six instead of 288 alone gives a null on the fixed inventory.

Write |j⟩ for the word with colour 2 at j and 1 elsewhere, in a common transported basis in which only colour 2 sees the pulse. A folded position is the pair j,5−j labelled by the smaller index. A serves 12 and 34. B serves 01, 23 and 45. A sweep F does A then B.

1. Start sharply at 290 for the even arm or 481 for the odd arm. Enrol only 290 and 481 for one exchange. Hold the others fixed. Give 290 three +π/6 pulses.
2. Enrol the full guide. Run one sweep. Independently reverse the phase of the outer pair with probability 1/2 and of the central pair with probability 5/12. Give each member of a selected pair six +π/6 pulses. Use three of each sign on other sites.
3. Repeat the full sweep. Draw m uniformly from 0,1,2. Give folded position j phase 2πmj/3 modulo 2π. Four signed slots at each address suffice using net angles 0 or ±2π/3.
4. Pool every trial of a given arm. Leave the random settings out of every later decision and histogram. **The stationary prediction concerns this pooled experiment.** A run selected by its pulse settings need not be stationary.

The first exchange sends the two sharp inputs to (|2⟩+i|3⟩)/(1+i) and (i|2⟩+|3⟩)/(1+i). The same phase i at 290 therefore produces the two central combinations (|2⟩±|3⟩)/√2 up to scalar phases. Reflection J reverses the six positions. The remaining layers and paired pulses commute with J. In the normalized basis (|j⟩±|5−j⟩)/√2 the first sweep gives

    (i/2, 1/2, (1−i)σ/2),   σ = 1 for even, −i for odd.

The outer population is now 1/4. The second A layer leaves it there and gives the centre 1/8 without the central sign, 5/8 with it, in either arm. For a sign probability r this averages to 1/8+r/2. The independent outer sign cancels interference between positions 0 and 1 when B divides their total equally. The last three-valued phase average kills all terms between distinct folded positions by 1+ω+ω²=0 for a nontrivial cube root of unity. Within each mirrored pair the coherence survives. Thus the three probabilities are

    (7/16−r/4, 7/16−r/4, 1/8+r/2).

At r=5/12 the exact result is Ω± = (I±J)/6. The trace distance to that target is |r−5/12|/2. Both targets commute with each layer. If the initial local phase misses π/2 by δ, add at most |sin(δ/2)| to the distance bound. This is the pure input distance before the subsequent common processing. A wrong start probability, an absolute bias in the fair outer sign and the total variation error of the final three choices add at most their sum by coupling. These bounds assume otherwise ideal phase operations. Measuring which central holder after the first exchange, even if the answer is thrown away, gives the half mixture I/6 in either arm. Turning off exchange pins the launch and defeats the common histograms.

**Minimality within this schedule.** Allow any random diagonal phases between the initial central exchange and successive A,B layers with no further routing, selection or measurement. A marker starting centrally cannot reach the outer pair at the first two layers. At layer three the first A has divided the central mass equally and B again sends half the intermediate mass outwards. At layer four the outer mass is still 1/4. Diagonal phases cannot alter these totals. Both targets require 1/3 on the outer pair. Five exchange layers suffice. This says nothing about the shortest controller, pulse slots or other schedules.

## Which reading changes, and who supplies the work?

Use independent trials for each stop. Read the [active odd rates and score Q](six_radii.md) and the [mean integrated phase K](phase_source.md) at a common A origin. For the held endpoint test, let A pass once and start 288's signed pulse immediately before B. At the fifth continuing count from that pulse compare the +π/6 hit rate less the −π/6 hit rate. All four earlier differences vanish.

| Start | Central odd rate | Mean pressure | Q | K per sweep | Held difference at 288 |
|---|---:|---:|---:|---:|---:|
| 290 | 0 | 1/6 | 7/3 | π/3 | −1/48 |
| 481 | 1/3 | 1/6 | 3 | π/2 | +1/48 |
| Side recorded | 1/6 | 1/6 | 8/3 | 5π/12 | 0 |

The four other links have odd rate 1/6 throughout these final ensembles. Error below 1/192 per hit resolves either signed difference from the zero prediction with margin. These are expected rates. No finite sample accuracy is assumed.

**The controls change Q.** Evaluate the same prospective six-holder score after each operation, using fresh copies. From the isolated exchange through the three pulse stages the even arm reads 3 → 2 → 13/6 → 7/3, the odd arm 3 → 4 → 13/4 → 3. Each intervening full sweep preserves Q. The first score is a comparison at entry to the guide. It does not price a change of enrolment. The pulses have identical settings statistics but the work of the controller is unmeasured. The free dynamics after preparation, the external cost of preparation and the identification of Q with gravitational stress are separate questions.

## The same small change on the full reference

Use all 729 three-colour words. With probability f=6/729=2/243 launch one of the two sharp central inputs. Choose 481 with probability (1+t/f)/2, otherwise 290. With the remaining probability choose uniformly from the 723 words outside the one-marker sector. They undergo the same programme. Each exchange and phase preserves the colour counts, so the uniform complement is unchanged. Ignore all mixture labels downstream. The result, for |t|≤f, is exactly

    I₇₂₉/729 + t D,     D = (Ω− − Ω+)/2 = Ω− − I₆/6,

where D is extended by zero. For the [fourth-signal control](fourth_signal.md) use t=1/128, hence probability 499/512 instead of 1/2. The held reading at 288 changes by 1/6144. The score changes by t/3 and the corresponding contribution to the integrated phase by πt/12. This construction supplies the small source comparison without injecting coherent pairs at distant sites.

## A separate test using only central return records

Keep the start fixed at 290. A supplied joint detector on 290 and 481 records whether the marker is in the pair. One common blank bit toggled by either marker and read only after both controls implements that question on this sector. A separate site record leaks the side. Each yes or no projects onto the whole corresponding subspace. Ask every four sweeps, eight continuing counts per holder. This slower protocol tests whether the same source can be selected from actual reports instead of a choice of launch side.

* Start counting gaps after the first yes. At the 97th yes, count how many of the 96 gaps lasted exactly one appointment. Report odd at 34 or more, even otherwise. If that report disagrees with the preselected target, give 290 a π phase immediately. Use matched cancelling slots otherwise. Make no decision past appointment 1024 and keep all timeouts.
* Continue the same detector with no more adjustments through appointment 1280 on every run. This uses 10,240 free counts plus the supplied instrument slots. Compare terminal tests on the entire ensemble, without later access to the controller records.

**Why the bound holds.** Before feedback, every history preserves the two orthogonal reflection sectors. A sharp start has equal squared weights. Within each sector a yes returns the normalized central basis vector c up to phase. If U is the fourth power of the folded sweep, the chance of another yes immediately is |c†Uc|², **13/128 even and 85/128 odd**. No component escapes forever. The rows c†, c†U, c†U² have squared determinants 3969/32768 and 1225/32768. An invariant unit-modulus no subspace would contradict this rank. Thus the successive gaps on the untruncated experiment are independent with the same distribution in each sector.

Use the two binomial tails on the untruncated sequence to bound a wrong timely decision. For lateness let Y=cc†, N=I−Y and

    L(X) = NUXU†N + (3/4) YUXU†Y.

Before any decision, fewer than 97 hits in 1024 visits has probability at most (4/3)⁹⁶ tr L¹⁰²⁴(Y). This uses the process without feedback up to the first decision. The completed subset need not be independent. Exact integer powers and the tails in the receipt bound wrong plus late by 151×10⁻¹² in each sector. At the decision the phase on 290 swaps the two coherent central amplitudes up to a sign. Their squared norms give exactly the erroneous weight after the choice. No hidden initial sign is presumed.

On the last 256 unread visits the channel preserves both sector traces. For each pair of sectors its 64th power differs in Frobenius norm by less than 1/1024 from the map X ↦ tr(X)I/3 on a diagonal block or zero on a cross block. The three squared norms in the receipt cover even, cross and odd, with the opposite cross block given by conjugation and transpose. The limiting map is a projection fixed on either side of the channel. Thus four blocks give Hilbert–Schmidt error at most 2⁻⁴⁰. Multiplying by √6/2 and adding the mistaken weight bounds the output trace distance by **153×10⁻¹²**. Any later event using the marker alone obeys that bound. A difference of two event probabilities costs twice this error. For the full reference mixture, apply this feedback only on the one-marker launch. Supply the uniform complement separately without feedback. The event bound is then multiplied by f. No assertion is made about events that also consult the earlier record.

With one sweep between questions the folded no maps coincide and the yes maps differ only by phase. No sequence of those answers distinguishes the two sectors. Recording the side on the decision hit restores equal sector weights, which the local phase cannot undo. These are checks of the measurement procedure.

## 2b · What remains for gravity

Either experiment prepares a source comparison on the specified guide. The [three terminal entropy tests](central_entropy.md) and [timed third colour](../row_27/central_timing.md) use the two preparations in different ways. The [fixed-volume test](six_radii.md) still needs an independent area and volume survey and a physical stress calibration. A directional field reconstructed from other records would help only with an identified common clock, apparatus and source. The imposed phase settings, pressure agreement and later signal probabilities alone imply no gravitational redshift, bend or rest mass.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws/reciprocal_seam_v4/openwave/row_26
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.central_record"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$p/test_central_record.py"
cd Lean && lake env lean -DwarningAsError=true "../$p/CentralRecord.lean"
~~~
