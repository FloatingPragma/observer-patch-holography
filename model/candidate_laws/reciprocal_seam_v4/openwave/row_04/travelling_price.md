# How much of the active price stays near the moving charge?

**Over 96.4% of the electric excess and active exchange price together lies within seven links of the lower in every one of the first twelve sweeps.** A same-width window centred at the original cut collects under 28.9%. Even considering only exchanges *without* the lower, over 95.6% lies near it. That share falls below 9.2% at counts 600–604, while the total price of those exchanges changes by less than .0017 radians per count from the first sweep.

The launch already spans seats 76–123. Even in sweep one the fixed window collects only about 28%. The comparison measures proximity to the charge. Inferring a departure from a single point would require a different launch. The neutral exchange share is particularly informative because contacts carrying the lower qualify by construction.

[Readings](travelling_price.json) · [Calculation](travelling_price.py) · [Checks](test_travelling_price.py) · [Charge recoil](../row_02/charged_pair/impulse.md) · [Survival test](partner_kick.md)

## Same launches, local prices

Use all eight [impulse preparations](partner_kick.md#the-same-eight-launches) on the 200-holder path from 4174 to 175. Release `20261203-electric-seams-v1`, Level 4, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`, archive SHA-256 `bcb6e3a640ca2d4214c754f6d02720a0b0754006203deb0b2831d1982c1e9593`. The wiring and priorities are archived. The readings here are simulated follow-ups with the same fixed exterior, parked faces and continuing records, including waits. Stop separate uninterrupted flights immediately before each native visit. Use no calendar conversion at the detector and no earlier position checks. Average the five successive prices within a sweep.

The [registered generator](../../SPEC.md#the-local-comparison) charges every link its electric square divided by 108 and every active contact π/2 times its odd exchange frequency, including the electric write. Separate the exchange reading into L-bearing contacts and the rest. On the latter only exchanging the upper U with a vacancy can give an odd answer. Call this contribution J. The two ends can check for L on either end without identifying which one. That check commutes with the sign. For J another holder can simultaneously report L at x off the contact. Ask whether **both ends** fall within seven links of x. Every L-bearing contact qualifies regardless of order. For the fixed window use index 100 (4925) instead of x. Count all attempts.

### Where the electric string enters

Write x for L's sharp position. All links j pointing right read Eⱼ = Fⱼ + 3[j < x] in thirds with the [fixed exterior](../row_02/charged_pair/README.md#what-changes-from-the-collision-experiment). Group the 56 interior links into 28 consecutive pairs starting at 72, each with baseline square sum b = f²+(3+f)². The following identity holds for each of the 200 positions.

    (Σ Eⱼ² − 28b)/108 =
        (6f+9)/108 × [x odd and 72 < x < 128] + distance(x,[72,128])/12.

A complete pair on either side contributes b. Only a pair straddling L can have excess. Count its full excess when both links fit the window. The outer string is the distance term. Count it in the denominator, credit none of it to the early moving window and credit it all there for the late upper bound. The fixed window touches no outer links. This subtracts the interior reading for L at 72, keeping the same exterior and stock. It fixes a cell convention. Including the large background would give different fractions.

A two-site shift inside moves no **net** electric price across this comparison. Individual links still record opposite changes. For the first moment Σ j Eⱼ²/108, starting at even x and moving two right gives −(6f+9)/108. Starting at odd x gives the positive value. A spatially weighted probe can therefore still see the string. With the same exterior an empty guide cannot replace L while preserving all outward sums.

### A moving control with the same charge and stock

Number the 199 neutral seats in order skipping L. Let V[x,r] be the amplitude for L at x and U at neutral rank r, including the corresponding writes. A neighbouring exchange that carries L preserves this order. On edge j its L-bearing price is therefore g Σᵣ |V[j,r]−V[j+1,r]|² with g = π/4. The remaining price J on that edge is g Σₓ |v[x,j]−v[x,j+1]|², omitting the two ends, with v indexed by actual addresses.

On a separately supplied copy retain the L density VV† in the ordered neutral ranks above (tracing out ranks differs from tracing out physical addresses) and put U uniformly and coherently on all neutral ranks. One preparation draws a column of V with its squared norm and uses its normalized L wave, replacing the rank by the uniform sum. The [neutral order identity](../row_30/neutral_clock.md#why-the-test-works) makes J exactly zero through every visit. Each neutral permutation fixes this sum. Each L transfer acts only on the lower and its writes. At preparation the electric and L-bearing readings match exactly, so **J is the entire initial difference**. Supplying this control afresh at any stop would isolate J there too.

The receipt launches the control once and then lets it evolve. In each of the first twelve sweeps the actual mean exceeds this moving control by .117 to .139 radians per count. The mean chance of L at or right of 4925 in sweep twelve differs by more than .0059. Thus the original control ceases to match the charge distribution. The travelling control leaves the vacuum calibration open.

## What the observers can discriminate

* For the first matching, measure electric excess, L-bearing exchange and J before and after on fresh trials. The electric increase of .000398 to .001683 equals the loss in L-bearing exchange. On that matching the total generator is conserved. J separately commutes with it because the U-vacancy swap has no electric increment and the active contacts are disjoint. Turn off electric evolution for one visit while retaining the same electric reader. The apparent gain in the sum exceeds .000478 on every launch. These are the three rows of `first_matching`.
* The active price immediately before visit two exceeds that before visit five by over .517 on all eight releases. The intervening changes add up to switching work, since each separate visit conserves its own generator. A freely transported conserved mass cannot be identified with this instantaneous reading.
* In sweep twelve, take just J on contacts entirely on the 4925 side, including 4925. Subtract the negative impulse result from the positive one. The contrasts in millionths of a radian per count are −3.73 and +10.37 for the first and second profiles on f = −1, and −11.76 and +15.81 on f = 0. The signs agree with the earlier late recoil comparison. Dividing each right-hand reading by total J reverses the first sign on f = −1. These responses establish no directed conserved energy current.

The window bounds allow .00001 absolute error per aggregate component in the receipt. The unnormalized right-hand signs require finer resolution, for example .000001 per reading. These are numerical sensitivity tests. The comparison uses an explored window and a finite preparation. The [rest-energy argument](../rest_reference/stress.md) additionally requires an independent weighing of the same complete source, including support and switching work, calibrated geometry and a matched blank. This experiment supplies a local contribution to test against such a weighing. It yields no absolute particle mass or gravitational response.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_04
.venv/bin/python -B -W error -m "$p.travelling_price"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_travelling_price"
~~~
