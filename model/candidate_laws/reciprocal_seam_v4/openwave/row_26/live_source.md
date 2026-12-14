# Two local repeats predict three overlapping modular readings

**2a · Observer measurements.** At the first visit, holders 16 and 4 on Level 1, or 290 and 483 on Level 4, each ask whether their colour repeats. Together their rates predict three regional entropy derivatives and a mean active duration price. This holds for the [shared reference](overlap_reference.md) and stationary changes within a common colour plane. A separate five-holder entropy comparison gives a different answer.

[Calculation](live_source.py) · [Frequencies and archive hashes](live_source.json) · [Exact finite check and controls](test_live_source.py)

## What the holders compare

Use the [verified paths and fixed exteriors](shared_relays.py) on 12–16–0–4–8 and 291–290–481–483–480. The [Level 4 path](shared_relays.md) uses global bridges throughout. The Level 1 comparison uses two links on cycles outside the active tree. Number links from 1. Layer A visits 1 and 3, B visits 2 and 4. All four remain live. These are simulated releases. Start a fresh copy for each requested stop or joint branch measurement. A holder counts continuing records from release, including waits. No earlier measurement or tag replacement precedes a test.

Across the first A, the two named holders measure in a random choice of four bases, repeating the same basis before and after. Their contacts are disjoint, so both can measure on one copy. If their repeat rates are r and t, the [single visit identity](../consensus/duration_source.md) gives odd frequencies x = 3−4r and y = 3−4t. For an independent comparison the three consecutive triples measure their own [calibrated branch weights](patch_charge.md) at launch. Their Q scores assign 0 and (1∓1/√7)/2 to the three outcomes, with the first and third triples reflected.

For any sweep-stationary preparation in the common two-colour plane, including common rotations and their mixtures, the four link odd rates are x,y,y,x. At the A origin the three launch scores are exactly

    Q₁ = Q₃ = (4x+3y)/7,       Q₂ = (x+6y)/7.

They repeat at the B origin by reflection with the local visit ordering reversed. Each sign is constant through its own layer, hence through the other layer in expectation by stationarity. For the registered generator an active odd costs 2g, g = π/4 radians. The mean active price D per continuing count is 2g(x+y), half the sum over four contacts. The fixed electric price on the path is common to all settings and cancels in differences.

For a stationary variation from the shared reference, δHᵢ = 2s δQᵢ in nats for the three complete regional registers, s = .5500725326 to displayed precision. Thus

    (5 δH₁ + 2 δH₂ + 5 δH₃)/12 = s δD/(2g).

This combination is fixed by the two coefficients of x and y, reflection and normalization. It does not assert entropy additivity. Absolute repeat errors ε cost at most 4ε on each Q and 16gε on D for one setting. At the calibrated s, a difference of settings costs at most 16sε on a regional modular difference.

## Finite verification

Write X,Y for the odd projectors of the local A,B contacts of a triple. With V = I−(1+i)X its local branch score is (3X+2Y+2V†YV)/7. The other two contacts remain present in the **five**-holder sweep F = BA. The test restricts these permutation operators to binary words with zero, one and two occurrences of the second colour. Flipping both colours covers the remaining populations. Off-block entries of the preparation have no effect on these comparisons.

On each block of size d = 1,5,10 the first word is cyclic for 16F. The test checks the d independent iterates modulo 5 with i mapped to 2, sufficient for independence over the complex numbers. Every matrix commuting with F on this block is therefore a polynomial of degree below d in F, as its action on that word determines all columns. Check that each of the five claimed operator differences has zero trace against every such power. After clearing denominators the entries are Gaussian integers. The largest power used has entries bounded by 16⁹, each difference by 100 after scaling, and each trace has at most 100 terms, within exact binary64 integer arithmetic. This proves all five **mean** relations. Averaging common colour rotations leaves these permutation readings unchanged.

## What fails on a live path

* Mixing in 1% of the uniform comparison raises every Q from .22387605 to .22471421. The active price increases by .00263317 radians per count. Each modular difference is .00092210 nats. These are the first derivatives times the step, with no extrapolation to a finite entropy equality.
* For an independent stationary control use the normalized positive operator I + Re(F²) in the plane before rotation averaging. The three branch readings give .20398126, .22927400, .20398126. The isolated three-stop formula (2p₀+3p₁+2p₂)/7 on the actual active pairs gives .20398126, .23770492, .21241218. The neighbouring visits matter even though the input returns each sweep. The two-repeat rule above predicts all three.
* Toward that control the outer entropy derivatives are −.02188714 each and the middle derivative is +.00593854. The active price derivative is −.04925805. Resolving the **whole** reference in its 192-dimensional support gives +.14368645 nats from the change in expected negative log reference weight. Toward the uniform control both the price and whole entropy derivatives are positive (+.26331655 and +.55131517). Thus no single gain converts the total price derivative into this whole entropy derivative. The whole measurement requires its own calibrated receiver.
* Without stationarity a plane singlet on link 2 with all other colours independently uniform gives x = y = 1/4, yet Q₁ = Q₂ = 4/7. Even matching all three launch marginals, as in `same_triples`, permits a different next visit. The two rates alone cannot certify stationarity.

The 2b consensus geometry step remains open. These readings supply neither a proper clock or area nor an identification of gravitational stress. They do not transfer through a disturbed [echo](live_echo.py) without checking its trajectory.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.live_source"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_live_source"
~~~
