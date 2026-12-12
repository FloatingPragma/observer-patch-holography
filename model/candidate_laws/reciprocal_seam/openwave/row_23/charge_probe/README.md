# Can two charge records detect a change of the travelling modes?

**[Does the cheapest active charge change another pair’s price?](../dynamic_scale/README.md)** Four charge placements attain the lowest stationary field cost for an ordinary opening, 0.202919. At a common time resolution two of the four responses fall below half strength. The extra variation requires reversing the opening coherently. Recording the charge location removes it. The threshold identifies an eligible preparation. Intrinsic running remains open.

**A local charge comparison detects a change that leaves every vacuum reading at the pair unchanged.** The two holders let a double and vacancy form two singles. After a free wait they try to undo that opening. Use the vacuum on one bank and a random one-quantum input on another. The two return signals together test every direction in the 26 travelling modes for a difference in how they propagate at the two charge locations. This requires the lossless linear comparison stated below.

The registered calculation gives **no such difference**. A second, frequency-resolved test measures the strength of the impulse itself. After calibrating the incident wave, that strength is constant. Moving a single balancing colour reverses the signs of all three stationary charge beats while preserving this result on every line. None of those beats identifies a universal onset.

[Reports](result.json) · [Producer](study.py) · [Independent replay](test_probe.py) · [OW23 test](../../solutions/row_23.md)

## The observer comparison

Use exactly the [empty-radiation experiment's preparation](../free_response/README.md). The archive supplies the complete Level 1 contact chart of observer 0 and the three strict contacts in release `20261203-electric-seams-v1`, seed 2026120113, mounted manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The following readings are simulated on new copies.

* At one listed contact put a double at the first holder and a vacancy at the second. Prepare colours at 12, 19 and 45, neutral upper singles elsewhere. Use the stationary gradient, zero magnetic centre and [c1–c6](../../../SPEC.md#declared-construction). The two ordinary strict outcomes transfer 0 or +3 in thirds. Keep both private coins. Include the relative minus of the opening in the definition of the moved word.
* Leave the two singles alone for 1 or 13 continuing comparisons on their own record clocks. No further service, exchange, pulse or reading occurs in the wait. On separate copies verify the sharp charge locations. They still have probability ½ each, for every input. The [free-interval argument](../released_onset/PROOF.md) fixes these weights.
* On coherent copies the two original holders apply the c1 inverse at the appointment. Turn just the moved word by 1 or −i before the inverse on matched copies. From the two blank probabilities recover z = (2P₁−1) + i(2P₋ᵢ−1). Count every nonblank against the blank. Equivalently each of the two nonblank outcomes has probability (1−P)/2. Erasing the path is essential. A perfect inaccessible copy of the charge location gives z = 0, in which case the inference fails.

This time **only the charge-pair return is measured**. The detector needs no access to the outgoing radiation. It does require calibrated phase settings, an inverse including the link record, and specific incident packets. The random input selects a single quantum uniformly among the 26 orthogonal frequency directions. Its density on the one-quantum space is the identity divided by 26. No flag selects trials.

## What two preparations can rule out

On each history assume a passive linear transformation on the same 26 modes, allowing any unitary mixing, together with displacements and a scalar phase. “Passive” here means linear and number preserving apart from the displacements. Mixing different frequencies can cost work. No extra environment, loss or squeezing enters this comparison. The [oscillator step](../../row_04/quantum_flight/PROOF.md) and [translated histories](../released_kernel/PROOF.md) belong to this class. The [earlier independent loss test](../free_response/README.md) covers a different class of alternatives.

Write U and V for the one-quantum rotations on stay and move, including the wait. Let d be the relative displacement at the output after erasing the link. On vacuum,

    z₀ = exp(iγ − C/2),     C = ‖d‖² = −2 log |z₀|.

On a one-quantum input f, the ratio z(f)/z₀ is

    f† U† K V f,     K = I − d d†.

Indeed the matrix element of D(d) between single excitations j and k, divided by its vacuum element, is δⱼₖ − dⱼ dₖ*. Expanding the normally ordered displacement leaves only the identity and one lowering followed by one raising. All scalar phases, including the stationary charge price, cancel in the ratio.

For the random input use its measured zₘ. Taking the trace gives

    B = 26 (1 − Re(zₘ/z₀)) − C
      = tr[(V−U)† K (V−U)] / 2.

The equality uses unitarity on the **whole** space. When C < 1, K is positive definite, so

    (1−C) ‖V−U‖²_F / 2 ≤ B ≤ ‖V−U‖²_F / 2.

Here the squared norm sums the squared entries. Zero proves identical rotations on every mode, even combinations that one chosen packet misses. Within these passive transformations it gives identical number-preserving action in every number sector by taking symmetric tensor powers. It cannot exclude common rotations, a new scalar price, changed displacements or other interactions outside the class. The result at one record fixes later rotations for a repeated identical step. At a single longer wait two genuinely different steps can agree.

### Can this test fail?

* **Same spectrum, different motion.** Let a be the measured opening displacement and H reflect just its direction, H = I−2aa†/‖a‖². Use the registered one-step rotation S on stay but HSH on move. Conjugation keeps every frequency. Since Ha = −a, the entire vacuum return, including its phase, agrees at every wait. The empty-output detector before erasure in the previous experiment also misses any such final number-preserving rotation. At 10–11 the new B is **0.169753** at one record and **3.279580** at thirteen. On the registered law B is identically zero.
* **A missed high frequency.** Turn the last line by an extra −2π/13 per record on move. Every reading at thirteen agrees with ordinary motion. B at one record exceeds 0.114 on every contact.
* **Controller ambiguity.** A conditional terminal operation V U† immediately before erasure can reproduce the changed motion exactly. Test a fixed impostor HSH S† with an immediate return. B already exceeds 0.1 at zero delay. The ordinary immediate return has B = 0. A controller adjusted separately for every delay could still reproduce the entire record. The experiment requires a trusted common analyser.

These changes are detector and changed-law controls. No such intervention occurs in the nominal wait.

## What sets the stationary beat?

Once the two free rotations agree, ask separately how large a displacement a the charged write supplies. Assume the measured common rotation is S = diag(exp(−iφⱼ)), one strict write at launch and its inverse at detection. The nominal angular frequencies φ span 0.36601 to 1.00875 radians per record. Let g be the signed stationary beat and Aⱼ = |aⱼ|². The [single-history identity](../../row_04/capture/PROOF.md) gives

    d = (Sⁿ−I)a,
    z₀(n) = exp[−ing + Σ Aⱼ(exp(−inφⱼ)−1)].

At one record, use a fresh quantum on each line j. With zⱼ its charge return,

    Aⱼ = (1−Re(zⱼ/z₀)) / (2−2 cos φⱼ),
    g = −arg z₀ − Σ Aⱼ sin φⱼ.

The reconstruction uses the short phase branch. A per-record phase can alias by multiples of 2π. An additional repeatable linear shift in the relative charge clock would be included in g. This formula uses the declared phase zero of the immediate ordinary return.

The stationary prediction comes independently from sharp charge copies. For incidence D, G the grounded inverse of DDᵀ on balanced sums, initial signed thirds q and transfer J on the contact, it is

    g = [(q+DJ)ᵀG(q+DJ) − qᵀGq] / 108.

That is the [stationary field price difference](../../row_13/radiation_exchange/PROOF.md) divided by six in the c4 clock convention. The comparison needs no price zero between inventories. It measures a transition between two charge placements. Repeating with the colour at 45 relocated to 0 reverses all three signs. This placement was chosen after inspection.

| Contact | Original g | Relocated g | Matched return / vacuum at 13 | Dark return / vacuum at 13 |
|---|---:|---:|---:|---:|
| 1–3 | +.00904724 | −.01747985 | .978864 | .992007 |
| 10–11 | +.00230915 | −.00762677 | .984658 | .990968 |
| 25–66 | −.01337247 | +.00587670 | .965269 | .996131 |

The numbers can change much more. Across every triple of distinct balancing holders excluding the opening, the 76,076 placements at **10–11** give a smallest absolute stationary beat of **1.04742 × 10⁻⁷** at 7, 60 and 72. The largest exceeds .0392. To verify this exactly put x = G[i,:]−G[j,:]. Expansion gives 36g = 2 Σ xᵤ − 3(xᵢ+xⱼ), summing over the three balancing holders. Evaluating that integer-scaled expression gives no zero on any of the three contacts. The impulse and every normalized line response stay the same. This is a minimum among these prepared transitions only. The smallest beat lies below the example uncertainty budget.

The last two columns use the [same incident packets](../free_response/README.md) as the prior test, with identical frequency powers and different phases. “Dark” there meant zero probability of empty radiation after an ordinary opening. Its charge return **does change** here. For the original impulse write b = a/‖a‖. Illuminate with b or its phase-shifted partner. The prediction is 1−|f†(I−S⁻ⁿ)a|² for the normalized return. The individual line powers from one record suffice given the incident phase calibration relative to the impulse. No line power establishes an unknown phase. Across the two impulse laws and three contacts the one-record reconstruction predicts both packets, the random input and the vacuum at record 13 to within 10⁻¹¹ in z. These held settings check internal consistency on the same chart.

The [independent sharp impulse calibration](../free_response/README.md) gives |uⱼᵀJ|²/(36νⱼ) from the normalized seam profiles uⱼ and νⱼ = 3 sin φⱼ. Divide Aⱼ by this value to test power gain. All 78 gains agree with one to within 2 × 10⁻⁶. As a control multiply the displacement on each line at writing and inverse by √(1+k/(9+k)), k = 18(1−cos φ). Keep the charge sums, incoming packets and sharp reference fixed. B remains zero, but recovered gain rises from **1.11698 to 1.48298**. This is an imposed change. Neither this shape nor its scale follows from a charge beat.

## Error and scope

Let every blank probability differ from the nominal expectation by at most 10⁻⁶. The complex errors are at most ε = 2√2 × 10⁻⁶. The nominal and perturbed vacuum lengths exceed .95 and the normalized mixed return has modulus at most one. Hence each ratio error and the error on C are at most 2ε/.95. The implied B is at most 54ε/.95, bounding ‖V−U‖_F below .019. With the common rotation, exact frequency calibration and fixed displacement model, the beat error is at most ε(1+Σ cot(φⱼ/2))/.95 < .000201. Both signs remain resolved. These tolerances would **not** resolve every line gain. The weakest single-line contrast drop is 2.81 × 10⁻⁸. The gain and prediction checks use rounded computed probabilities. No statistical precision is claimed.

The comparisons separate phase drift, passive charge-dependent propagation and an initial electric impulse on this observer interface. A change of effective coupling with scale and an onset from the lightest charged excitation remain open.

## Replay

The replay resolves the face modes at 40 decimal digits before casting the phase and the three write columns to double precision. It checks them against the flight calculation up to mode signs and uses the same grounded inverse as the placement survey. A one-unit change in a rounded input line can move the thirteen-record prediction by several reporting units.

Run from the RER root. Omit `--mounted` for the bundled chart.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_23.charge_probe
.venv/bin/python -B -m "$m.study" --mounted
.venv/bin/python -B -m pytest -p no:cacheprovider -W error -o consider_namespace_packages=true -q --pyargs "$m.test_probe"
~~~

The receipt gives blank probabilities for masks 1 and −i, and stationary rates, in 10⁻¹⁴ units. Each control pair lists vacuum then random. The four held reports list vacuum, matched, dark, random in that order. The two main banks give gains in 10⁻⁸ units. B uses 10⁻¹². Tests independently exponentiate oscillator translations in a finite number basis and solve the stationary flows by least squares.
