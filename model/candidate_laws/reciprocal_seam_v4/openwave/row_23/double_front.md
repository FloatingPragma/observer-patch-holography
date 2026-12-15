# A central electric pulse reaches the end by two different deadlines

**One local yes rate detects a departure from independent charge motion.** At holder 2967 a phase between two placements differing by one charge across the centre becomes visible at write 7. Two charges require write 9. In the second test **any common one-particle propagation** in the antisymmetric channel would give zero at every write, even retaining the pulse itself. The three temporal comparisons change in strength by a factor of 7.38 while the inferred pulse coefficient stays fixed.

[Probabilities](double_front.json) · [Replay](double_front.py) · [Independent interval checks](test_double_front.py) · [Circuit calibration](charged_edge.md) · [Earlier controlled encounter](charged_action.md)

## 2a · The records

Use the [Level 4 path](pair_kick.md), release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are simulated follow-ups. Index from zero.

    (2967,2964) (2996,2984) (3028,3031) (3030,2985) (2990,2991) (2989,2986)

For i<j prepare |ij⟩, the difference of colour orders 12 and 21 divided by √2, vacancies elsewhere. Both charges are +1 in thirds. Rightward electric readings are −1 before i, 0 between i and j, +1 beyond j. A parked lower at holder 1 and colour at holder 2 close the exterior. The test checks all 132 assignments. Supply coherent superpositions with their matching writes, common exterior and no record distinguishing the branches.

* Prepare (|45⟩+|67⟩)/√2. Use |46⟩ in place of |67⟩ for the one-charge comparison.
* At 3031–3030, add integer d to the central link via 3031→3030→3036→3039→3037→3029→3031. Keep the exterior fixed during the first A turn, then undo the circulation. Its preparation and removal are supplied, with no transverse propagation. Compare d=0, ±9, ±18, ±27.
* Alternate A inside parentheses, B across them. Holder 2967 counts continuing records from release, waits included. Ask once at write n on each fresh copy whether either colour is there. Keep all trials.

For occupancy probability p define Dₙ(d)=[pₙ(−d)−pₙ(d)]/2. The first responses at d=9 are +.0076555 at 7 for one charge and −.00025507 at 9 for two. The [interval calculation](test_double_front.py) encloses the latter in (−.00025508,−.00025506) using separate turns with every idle price included. Measuring the central electric reading before release and ignoring the answer would erase both contrasts.

## 1 · Why a moving pair matters

The centre waits at A. In units of radians per write its price changes by χ(2dX+d²) for initial central reading X. All other changed prices are common to both branches. Thus the pulse is equivalent to a phase on that link at release. With the electric registers retained, local [v4 turns](../../SPEC.md#the-local-comparison) touch only their endpoints and own link. The backward dependence of the end question first meets that link at B of write 2 when n=7. At n=8 the last B leaves the end untouched. Through 8 the dependence at the cut **after write 1** extends at most through site 6. But the two X=±1 branches differ in total occupancy on sites 7–11, zero versus at least one, even after A. Hence their interference vanishes through 8. This applies to any coherence between those two sectors on this path. Detectability at 9 requires a suitable launch.

On the antisymmetric basis |ij⟩ the exchange generator on a bond is the additive lift of the one-site matrix g(I−swap), g=π/4. With neither site occupied it costs zero, with one it has the given matrix and with both it has the trace 2g. Therefore replacing the electric price by arbitrary additive site prices gives the exterior square of one-particle motion. Under any such unitary the pulled-back end occupancy is one-body. Its element between |45⟩ and |67⟩ is zero because they have no common occupied site. Even arbitrary time-dependent one-body phase shifts and dispersion cannot produce this signal. The receipt retains the same pulse and applies nonuniform additive prices as a null control.

The registered electric price is χ(11+i−j). Its values at 45 and 67 sum to **2χ more** than at 47 and 56. This is the only departure from the common additive generator here. A [rank-dependent price](../threshold_readout/rank_price.md) could represent the same interaction. Different exchange symmetry, a detector asking about two sites or a drive changing later transfers would require a different test.

## Which coefficient survives a frequency comparison?

Choose n uniformly from 1 through 16. Average the signed answer times exp(−2πikn/16) to obtain Fₖ(d), using the same probabilities as above. For the two-charge test let Cₙ be the element of the unpulsed end question between the first and second branches. The phase difference gives Dₙ(d)=Im(Cₙ) sin(4dχ). Thus for x = Re[Fₖ(18)/(2Fₖ(9))] the held prediction is Fₖ(27)=(4x²−1)Fₖ(9). The short branch 0<36χ<π gives χ=acos(x)/36.

| k | abs Fₖ(9) | abs Fₖ(18) | abs Fₖ(27) |
|---:|---:|---:|---:|
| 1 | .000391764 | .000740400 | .001007528 |
| 2 | .000286948 | .000542306 | .000737965 |
| 4 | .000053064 | .000100287 | .000136469 |

All give 1/108, also predicted by the [separate two-lower test](pair_kick.md). A common gain per frequency cancels. With exact settings and absolute error ε=10⁻⁹ per probability including rounding, each complex reading costs at most ε, x costs at most 1.5ε/(.000053−ε), and χ less than .0000025. The held residual costs at most 16ε since the error in x times the measured denominator magnitude |Fₖ(9)| is at most 1.5ε. These are conditional resolutions.

The ratio calibrates the **applied pulse**. Any subsequent dynamics independent of d has the same sine factor. Thus even this interaction-sensitive end reading, divided this way, cannot test running during propagation. The Fourier bins are delay comparisons on the supplied schedule. Neither a lightest charged threshold nor an exterior gravitational force follows from the two deadlines.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_23
.venv/bin/python -B -m "$m.double_front"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_double_front"
~~~
