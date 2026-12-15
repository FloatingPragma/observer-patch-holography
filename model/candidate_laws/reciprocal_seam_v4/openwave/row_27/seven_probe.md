# Does a moving mark change a second signal's direction and time?

**Yes, for a particular pair of preparations. Both changes come from one interference term.** Reversing the measured current shifts the mean first report by 1/33 matched write among detected signals. The earliest possible reports stay fixed. A local phase applied only to the signal reverses the shift. Two further preparations have opposite currents and identical first-report statistics. This distinguishes an exchange effect from a calibration based on the measured current alone.

[Registered guide and original source](../row_26/seven_flow.md) · [Exact report tables](seven_probe.json) · [Calculation](seven_probe.py) · [Full colour-word tests](test_seven_probe.py)

## 2a · One sender, two receivers

Use A through G in the [holder table](../row_26/seven_flow.md#2a--identify-the-holders-before-predicting-anything). The registration is from `20261203-electric-seams-v1`, `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The experiment is a calculated follow-up on those contacts. Supply equal charges, the fixed exterior at G, matching copies, relative counts from release including waits, and the local detectors. The continuing writes belong to each holder. Observer 0's receipts identify the registration.

Keep the two history preparations of [the one-mark comparison](../row_26/seven_flow.md#controls-and-resolution). Colour 2 is the source. At five, C interchanges colours 1 and 3. C emits a distinguishable 3 with probability 6/7. When C holds 2 there is no emission. Keep that trial too. The action preserves the charge and adds a prepared probe. No further booking occurs. Every native exchange preserves both colour counts.

E asks whether it holds 3 at writes 7 and 11, B at 9 and 13. These are binary projective questions preserving the alternatives on a miss. The two receivers compare trial identifiers and keep the first yes by matched count. All questions can be scheduled locally without communicating earlier answers. Use separate copies for terminal questions about colour 2.

| First yes | E at 7 | B at 9 | E at 11 | B at 13 | No yes |
|---|---:|---:|---:|---:|---:|
| History +, out of 224 | 48 | 48 | 26 | 10 | 92 |
| History −, out of 224 | 48 | 48 | 28 | 8 | 92 |

These are exact probabilities in units of 1/224. The missed trials include non-emission. Every source sighting probability through nine is unchanged by inserting the probe and asking the scheduled questions. At seven the probabilities of seeing 2 shift from 1/7 to 1/7 ± 1/28 at D and oppositely at E. This gives the original velocities ±(1,−1,1)/56 from five to seven. At ten even the uniform component of the source can change under probing. The comparison does not assume an undisturbed trajectory.

## 2b · What changes on the shared chart?

Both arms have 33/56 probability of a first report in the window. Relative to the label at emission, the delay labels are 2,4,6,8. The mean among detections increases by 1/33 write from minus to plus. The mean direction changes by (B̂−Ê)/66, where the two unit bearings from C are

    B̂ = (b/√3,−b,h),    Ê = (0,1,0),
    b² = (1+1/√5)/2,    h² = (1−2/√5)/3.

Reversing the chart reverses both directions and leaves their scalar product unchanged. These are bearings of the receiving holders. No path in between has been assigned. Each receiver also has a direct local comparison. The second opportunity is four of its own writes after the first. The chance of a late first report changes by −1/112 at E and +1/112 at B per trial. Absolute errors below 1/224 per arm resolve either sign. Neither receiver's first opportunity shifts.

This delay label requires the supplied comparison between clocks. The experiment gives neither an independent proper duration nor a change of light speed. Time and destination cannot serve as independent geometric checks here. The fraction of late reports is fixed, and every change in their destination changes their delay label by two.

## 1 · Why ordinary exchanges suffice

For any source on this one-mark guide, let f be the chance that C emits the tag. At a fresh contact with the other side free of 3, half the incoming tag probability transfers. The two possible destinations are orthogonal irrespective of the other colours. CD at six and DE at seven give E the first f/4. BC at nine gives B the other f/4. After both misses the remaining tag probabilities at C,D,G are f/4, f/8, f/8. These include the probabilities of reaching the respective branches. No tag is at E, B, F or A on the surviving branch.

Write Φ_C and Φ_D for the unnormalized alternatives with 3 at C and D after those misses. Define Z as the inner product of Φ_C with Swap_CD Φ_D, extended to mixtures by averaging. Optionally apply a local phase exp(iφ) to colour 3 at C just after nine. It does not change any source or tag sighting at that cut. At ten CD acts again by (I+i Swap)/(1+i). The tag weights leaving toward D and C are

    3f/16 ± Im[exp(−iφ) Z].

DE at eleven gives E half the D weight. BC at thirteen gives B half the C weight, since no other tag can arrive at B before then on these branches. The miss at E leaves that C alternative intact. Consequently

    Pr(E11 first) + Pr(B13 first) = 3f/16,
    Pr(E11 first) − Pr(B13 first) = Im[exp(−iφ) Z].

The latter equation gives a direct measurement of the overlap in two quadratures. A π phase exchanges the two late probabilities. Randomizing between 0 and π removes the entire contrast. Swapping which of the two marked colours serves as signal preserves the reading. The [independent calculation](test_seven_probe.py) checks all input columns and their interferences with the full 3⁷ colour words. The early and summed comparisons are operator identities. Thus the finite exchange model already accounts for these shifts without any variable travel time in the contacts.

## Can the observed source current predict the response by itself?

Use [the two sign settings](../row_26/seven_sweep.md) on separate copies at five to specify the family. In this paragraph XY denotes i(|X⟩⟨Y|−|Y⟩⟨X|) on the single-marker alternatives. Prepare at release the inverse image of the following five-write mixture, with coefficients giving a positive matrix.

    H = DE + EG
    N = AE − AG + BE − 2 BG + EF + FG
    ρ = (I + λ H + ν N)/7

The table above uses λ=±1/2, ν=0. The real parts agree, so every pair odd rate at five agrees before tagging. The N term leaves **every colour-2 sighting from zero through eleven** unchanged in each of three programmes, with no tag, with tag alone and with tag plus both receivers at φ=0. This statement compares changes in ν within each programme. It does not assert agreement of all phase-sensitive readings. All three programmes give V=λ(1,−1,1)/28.

Let d₀ and d₁ be the measured differences E11 first minus B13 first with φ=0 and π/2 respectively. Direct propagation gives

    224 d₀ = 18 − 4λ − ν,     224 d₁ = −12 + 2λ + ν.
    λ = 3 − 112(d₀+d₁),        ν = 6 + 224(d₀+2d₁).

For instance λ=±1/20, ν=∓1/5 gives two positive preparations by strict diagonal dominance. They have opposite source velocities, yet identical full first-report probabilities at φ=0. At φ=π/2 their d₁ values differ by 1/1120. Conversely at fixed λ a change in ν alone changes the measured delay and direction. The two-setting inverse is restricted to this family. If each raw late-event frequency is accurate to ε, the errors in λ,ν are at most 448ε and 1344ε with exact apparatus.

This excludes inferring a unique bearing or delay change from that source velocity and the listed sightings and prices. A gravity implication would still have to identify the common stress and independently calibrated clock and bearing comparison on the same source, including how to distinguish the exchange contribution.

## Do all phase settings together fix the velocity?

**No.** Replace H on both original arms by

    T = AE + AG − BD − BG + EF.

The preparations (2I±T)/14 are positive. Each link on the path D,B,G,A,E,F contributes its signed imaginary off-diagonal entries and a unit on both incident diagonals, a positive two-site block. Complete the diagonal to 2I. All source sightings through eight are uniform and all odd prices at five agree with the original arms. Both velocities are now zero. Yet each replacement has the **same entire E/B report law** as the corresponding original arm, for every signal phase. This does not make the sources indistinguishable to the sign detectors on unprobed copies.

The [test](test_seven_probe.py) verifies zero contrast for T−H on the two quadratures and the first two reports. These suffice by the overlap formula. Even retaining all four binary answers adds no discrimination. After E7 yes, E11 repeats with probability 1/2 and neither B opportunity is reachable. After B9 first, B13 repeats with probability 1/8 from three stays at BF, AB and BC. After either late first report no further hit is possible in the window. This accounts for every word including all misses.

The argument allows arbitrary additional local phases applied solely to colour 3 **between writes**. On each unmerged branch the tag has a unique route to each available holder. Its phase is common to all the other colour alternatives for that route. Only the relative phase between C and D before ten affects the report probabilities. After that meeting the two late routes stay separate through thirteen. This leaves open changed launch sites, other colour questions, other schedules and longer horizons.

## What the same probe resolves on steady inputs

Use the two perturbations X,Y of [the steady comparison](../row_26/guide_balance.md). For a self-contained specification take the single-marker sweep F from count five to nine, with each (I+i Swap)/(1+i) and no electric term. In the basis I, Re F, Im F, Re F², Im F², Re F³, Im F³, using Hermitian real and imaginary parts, the coefficients are

    X = (−12, −16, −26,    8, −16, 16,    0)
    Y = (504, −58, 812, −544, −40, 96, −208).

For positive (I+xX+yY)/7, every unprobed sighting is uniform. Every pre-visit odd rate on its active link is unchanged. This follows for all sweeps by commutation and four exact comparisons per holder. The [checks](test_seven_probe.py) include positivity for x or y alone at ±1/16. At eight, the inactive prices on CD and BF are (1+x)/7 and (1+y)/7. The probe predicts them on separate unprobed copies from

    u = 112d₀−9 = −7x+y,         v = 112d₁+6 = −4x+2y,
    x = (v−2u)/10,              y = (7v−4u)/10.

These calibrations require the stated family. The same two numbers cannot select between families. Even a steady source with zero motion can change the second signal. The sharp probe disturbs these sources. At D on write eight the colour-2 probability changes by (x−y)/14.

**Weak emission control.** At C rotate the blank into colour 3 with probability s instead of always interchanging them. Every first-hit probability is multiplied by s. The no-tag alternative evolves from the one-marker input attenuated by the diagonal operator K with entry 1 at C and √(1−s) elsewhere. Tag and no-tag sectors never mix under the release or these questions. For any unconditional colour-2 sighting the error relative to no injection is bounded by

    1 − √(1−s) + sf/2  ≤  3s/2.

Indeed the difference between ρ and KρK has trace norm at most 2‖I−K‖ by expansion. The remaining emitted block has trace sf. Dephase the two sectors, which leaves these readings unchanged, and take half the trace-norm bound on the normalized inputs. Subsequent common operations cannot increase it. Thus disturbance can be made small, with raw frequency errors amplified by 1/s in recovering the sharp-probe rates. This limit does not make a detected trial undisturbed.

## Replay

In the [receipt](seven_probe.json), divide the rows by the stored scale, combine with weights 1,λ,ν and divide by seven. Source tables start at count zero. Only matched fresh copies are compared across terminal stops.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$m.seven_probe"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_seven_probe"
~~~
