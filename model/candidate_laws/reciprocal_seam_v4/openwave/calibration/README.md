# Can the Collider put a rest energy beside each excitation?

13 December 2026 · [Registered v4](../../SPEC.md) · [Row review](../REVIEW.md) · [Earlier collision and recoil tests](../consensus/README.md) · [Reading rules](../../../../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md#readings-routes-and-theorem-led-rows)

**Keep the rest energies unassigned.** The same observers can distinguish an interaction that keeps three neutral replies close, a phase left after a collision and a cost of changing an electric reading. All three comparisons survive an arbitrary change to the price common to every complete alternative. The [two-source ambiguity](../consensus/REFERENCE.md) and the [charge store calculation](STORE.md) show why even noiseless data of these kinds cannot supply the missing rest energies. More sites would leave that ambiguity intact. No new Level 202 settlement was made.

## What the observers would see

On the same 457-holder path, put three neutral signals in a prepared travelling pattern. Let each holder count its own continuing records from release. At count 280 ask each which occupation it detects. Compare the three addresses. In **99.4104%** of the calculated outcomes there are fewer than ten vacant sites in each gap. Now keep the motion of one signal exactly as before and change the phase only when two meet. The same close pattern occurs in **0.2237%** of outcomes. Neither end is reachable yet. The difference singles out the effect of contact. Three neutral upper reports still need separate evidence to count as the three quarks of a baryon.

| Question | Result on the stated preparation | Remaining premise |
|---|---|---|
| [04 · Does an exchange comparison persist?](INVARIANT.md) | A positive local sign sum survives every complete sweep on a neutral open path in any fixed priority order. [A collision phase](SCATTER.md) is visible after separation even between alternatives with identical old position readings. | These results extend the diagnostics. The [reviewed proof](../consensus/REVIEW04.md) remains scoped to one private disturbance. Independent selection of the release is open. |
| [13 · Do three replies stay near one another?](RELEASE.md) | The [sign bound](TRIO.md) controls a wide aperture. The [packet prediction](SPEED.md#all-complete-sweeps) gives at least 98.3172% below ten vacancies at all 51 complete-sweep stops through count 350 with the stated calibration. | Identify the charged groups and compare their persistence against all allowed separated products on the same measured scale. |
| [14 and 15 · Can a compensator fix the price?](STORE.md) | Two displacement tests recover an added 1/18 at one end. The [collective branch with positive inertia](INERTIA.md) spreads as its speed approaches zero. A common price remains invisible. | Establish both identities and the neutral profile. Supply a separately priced conversion or derive an independent relation from the reconstructed geometry, including the scale and work of the apparatus. |
| [23 · Does a charge screen two scales differently?](SCREEN.md) | The transmitted fractions are .599653 and .947025 in a coherent medium. Marking the initial location restores one at both scales. [Eight input settings](LINEAR.md) independently predict a change of sign between broad and fine returns on odd sweeps. | Separate preparation dependence from an intrinsic response with an onset predicted from the law's lightest charged scale. |
| [Which action carries the reading?](RESPONSE.md) | The release action has a periodic symmetry giving the conserved mean. [Diagonal field corrections fail](DETUNE.md). A relative phase meter works for a single mobile marker and for its three-site complement. | Construct a common local observable for multiple mobile charges with additive independent limits, and connect it to measured work and stress. A spacetime volume action still needs the [same-region geometric premises](../consensus/README.md#clocks-and-the-geometry-inference). |

## What to test before changing the rule

Keep the [twelve-current comparison](../../GAUGE.md) and the primary repair unchanged. A [four-holder test](LOCALITY.md) beyond the complementary marker admits a conserved comparison on two lowers and two identical colours. The detector uses at most three successive holders per setting. Selecting its coefficients uses the full guide. Test whether one local prescription for those coefficients transfers unchanged to a different exterior and a longer guide while returning the neutral and disconnected limits. Adjusting only a function of sharp field and address reports already fails on three holders.

Before comparing catalogue masses with external data, the same identified excitation must have an independently priced creation or conversion measurement, or a finite chain from its motion to rest energy with a calibrated ruler and clock. A change in inventory common to the entire apparatus, a beat between two modes and a dimensionless breakup margin answer different questions. No mass target entered these calculations. V3 remains the reference. V4 remains a research candidate. The public pin, grades and filing hold are unchanged.

## Replay

Release `20261203-electric-seams-v1`. Level 1 manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. Level 202 manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The archive supplies wiring and prior services. The calculations use supplied coherent preparations, held exteriors, terminal analysers and registered follow-up visits. These are model probabilities. The two Node replays read native Collider enrolment and WebAssembly operations. The 457-holder computation uses the deposited path and a separate C++17 solver for the same neutral gate. It is a finite guide calculation.

From RER, omit `--mounted` to use the deposited inputs. The raw three-upper calculation uses about 250 MB for the amplitude array and compiles in a temporary directory.

    d=model/candidate_laws/reciprocal_seam_v4/openwave/calibration
    m=model.candidate_laws.reciprocal_seam_v4.openwave.calibration
    node "$d/../consensus/headon.mjs" ../large-defect-collider
    node "$d/screen.mjs" ../large-defect-collider
    for r in invariant trio release speed window inertia scatter store screen linear detune response locality; do
        .venv/bin/python -B -W error -m "$m.$r" --mounted || exit 1
    done
    .venv/bin/python -B -m pytest -q -p no:cacheprovider -W error -o consider_namespace_packages=true "$d"
    (cd Lean && lake env lean -DwarningAsError=true "../$d/Invariant.lean")
