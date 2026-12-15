# When a shared colour record gives a sustained excess

**Averaging the shared pointer comparison uniformly over all fifteen pairs gives a positive, stationary increase in the conserved guide score. The mean longitudinal pressure also increases.** This preparation has a sharp restriction. Changing how often the pairs participate cannot produce a different stationary profile while keeping the same protocol. Two measurement settings expose this failure. Each needs only one further visit after the initial checks.

[Observer comparisons](pointer_stress.json) · [Calculation](pointer_stress.py) · [Exact four-holder test](test_pointer_stress.py) · [Pointer and reference](shared_pointer.md) · [Contact phase and pressure](../row_27/collision_phase.md)

## 2a · Pool the choices and keep every attempt

Use 288–291–290–481–483–480 in that order, indexed 0 to 5. Take the [Level 4 guide](../row_26/six_radii.md) with both compensators, equal charges and fixed exterior. Use release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. A visits 12,34 and B visits 01,23,45. Each holder counts every continuing record including waits. These are simulated follow-ups.

Use the [full three-colour reference](../row_26/joint_regions.md) at q=1/2. Draw one pair uniformly and let those two holders record a sum or a difference by the [same coherent pointer procedure](shared_pointer.md). Do this once. The observers can compare the two pointer trits later. Include all choices and outcomes without using them to control the subsequent visits. Pooled stationarity below concerns the material comparison. It need not hold conditional on the pair or its record. The reference, choice, entangled pointers, labelling, analysers and clock alignment are supplied.

Measure equal-colour rates in one common random choice of the four bases. Let p be one minus twice this rate, the odd probability. The reference has p₀=17/73 on each pair. With one of the two members of a tested pair participating in the pointer, the unread record dephases that member. The swap mean falls from 1−2p₀ to the common-basis match (1−p₀)/2. This adds d=(1−3p₀)/4=11/146 to p. If both participate, only the difference procedure makes this change. For any tested pair there are eight choices touching one and one choice touching both. Hence with h=d/15,

    p_sum = p₀ + 8h,    p_difference = p₀ + 9h,    Δp = h = 11/2190.

The two pooled preparations are invariant under every holder permutation. The reference has this symmetry, and exchanging the selected parties merely relabels the difference flag by its negative. Therefore each preparation commutes with every swap and with every registered turn, through arbitrarily many unprobed visits at either starting order. Individual colour statistics stay uniform.

## Test the pressure on the same material

Use [the local balance](../row_26/stress_balance.md) after subtracting the common electric term. At an end read twice the neighbouring p. At each interior holder take the active p plus twice the other neighbour's p after an isolated active turn on another copy. The isolated comparisons are extra apparatus. Check the total independently by averaging the [three-stop measurements](shared_pointer.json) on the native schedule. Let E,F,S denote the centred energy, current and longitudinal pressure in the guide's comparison units. The signed momentum reverses at each visit. The energy current vanishes because the score minus the active contribution equals 2p on both sides of every inactive link, including waits.

| Difference minus sum in units h | 288 | 291 | 290 | 481 | 483 | 480 |
|---|---:|---:|---:|---:|---:|---:|
| E at either origin | 2 | 3 | 3 | 3 | 3 | 2 |
| S at A | 2 | 1 | 1 | 1 | 1 | 2 |
| S at B | 0 | 1 | 1 | 1 | 1 | 0 |
| Mean E+S | 3 | 4 | 4 | 4 | 4 | 3 |

The momentum current contrast is −2h across each active link, 4h across an inactive link and 0 or 2h outside each end at A or B respectively. The mean across **every** face is h, so the excess leaves no interior mean momentum gradient. The walls receive momentum. Total ΔQ=16h=.08036530 is conserved. The mean E+S over A and B summed on 23, 1234 and the full six is respectively 8h,16h,22h. For any trial contraction with |v|<1, (ΔE−2vΔF+v²ΔS)/(1−v²) is positive at each site. The settings implement a contraction of the measured components. They do not establish physical velocities.

**Independent live check at 290.** Use both origins and the [contact phase detector](../row_27/collision_phase.md). Keep all other contacts live. At the registered phase the sum of the two real fringes gives each rotated odd probability as 1/3−4 Re(Fₓ+Fᵧ). The initial active match and two such readings give the following absolute means, at both A and B.

| Procedure | Match | First rotated | Other rotated | Ordered score | S |
|---|---:|---:|---:|---:|---:|
| Sum | .363470320 | .273059361 | .273059361 | .819178082 | .273059361 |
| Difference | .360958904 | .278082192 | .278082192 | .834246575 | .278082192 |

For the pressure add the rotated rates and subtract the initial odd probability. Error ε per sign frequency costs at most 8ε per rotated rate, because four signed means each cost 2ε. Allow the same ε on the initial match. Pressure contrast error is at most 36ε and E+S contrast error at most 64ε. Even ε=.0001 preserves the signs on this instrument under the calibrated angle. These are sensitivity requirements.

**Same record, opposite sign.** Use the [randomized pointer phase](shared_pointer.md#two-controls-with-the-same-pointer-answers) on both procedures before pooling. The pointer distributions remain identical to the previous ones on every selected pair. The changed sum coherence reverses the contrast to −h/2 on every pair. Permutation symmetry still holds. Thus every signed entry above reverses at half magnitude. A record count alone cannot fix this sign.

## 1 · Which profiles survive unchanged?

Let wᵢⱼ be any common selection probabilities in the two procedures. At release the odd contrast on pair ij is aᵢⱼ = d wᵢⱼ. Measure all fifteen pair contrasts on fresh copies immediately, after A alone, and after B alone from the same initial material. Every pair match can be scored from the same six answers per trial. The test uses no isolated reversals.

Take four consecutive holders. Apply the two disjoint outside turns and test the middle link. Only choices within the four can contribute to the contrast. Omitting either participant removes it by partial trace. Numbering these four locally from zero, the post-turn odd contrasts for the six possible choices are

    selected     01   02   03   12   13   23
    ×2920         0   39   71   71   39    0.

The [rational check](test_pointer_stress.py) expands both turns on all 81 colour words. Each contribution to the pulled-back middle swap compares a word with a permutation of it. The random ray phases therefore cancel. For ray support of size k each entry of its projector can use 1/k if both letters are supported and 0 otherwise. The complementary preparation uses half the difference from identity. Average the three preparations with weights (14,32,27)/73, then multiply by the difference of the two equal-flag indicators. The real factors of the two turns and the odd test give 0 or ±1/8.

Consequently every new contrast across two active pairs is a **strict convex average** of all four previous cross-pair contrasts with weights 39,71,71,39 in the displayed order divided by 220. Relabel the four positions for any such comparison. One active pair and one waiting site give a half average of the two old contrasts because the input is real and the imaginary commutator drops out. A tested active pair or two waiting sites retain their own contrast.

If every contrast survives a visit, the largest in each four-entry block must equal its strict average. Hence all four agree. The two-entry blocks likewise agree. Surviving A and B separately therefore requires invariance of the selection probabilities under **each individual neighbouring swap**. These generate all permutations. Uniform selection is necessary, and the earlier proof shows it is sufficient for full stationarity through both layers. For instance, selecting only 291,481 gives a change of 39/2920 at 290,481 after A, corresponding to a match contrast of −39/5840 as in the [earlier reading](shared_pointer.md). The result concerns this single pointer procedure with the same distribution in both arms.

**Tolerance.** Let A and B now denote the two 15 by 15 averaging matrices just derived. Put H=2I−A−B and J the projection onto the constant vector. The exact check verifies that D=(H+J)⁻¹−J has absolute row sums below 12 and DH=I−J. If every measured contrast changes by at most t and each match frequency is accurate to ε, then every component of Ha has magnitude at most 2(t+8ε). Thus every initial odd contrast differs from h by at most 24(t+8ε). For zero reported drift and ε=.000001 this is below .0002. The calculation uses only the first visit from each origin. It does not iterate a closed evolution on the odd rates.

## 2b · Scope for excess gravity

This gives one sustained excess with an independently readable pressure and a profile fixed by stationarity on this guide. It is a difference of material readings on two interventions. The choice and cost of making those records, physical pressure including transverse components, proper radii, the conversion to ordinary stress and the common gravitational response of motion and light remain open. These groups are named observers, without a measured radial embedding. No galaxy profile, ordinary gravitational strength or excess acceleration follows from counting them.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_19
.venv/bin/python -B -W error -m "$m.pointer_stress"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_pointer_stress"
~~~
