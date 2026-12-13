# Can observers infer a rest frequency from a passing probe?

**Two collisions predict 1.85428 radians per sweep. A separate stationary measurement gives 1.85459.** These are relative phases of a prepared compact pair on the same 200-holder guide. The collision estimate uses a finite bandwidth correction. With only the central wave numbers the estimate is 1.86552, outside the detector error budget. The corrected model also predicts the fringe at a fifth speed to .000135 in complex amplitude.

The [finite incoming packet](packet_clock.md) has a slightly different return phase, 1.85311. The [outgoing comparison](outgoing.md) recovers this frequency after the encounter. The difference from the stationary value is measurable in the simulation. None gives a stock creation energy or a mass in physical units.

[Forecasts fixed before two follow-ups](passage_plan.md) · [Terminal frequencies](passage.json) · [Launch and flight](passage.py) · [Collider replay](passage.mjs) · [Position and fringe decoder](decode_passage.py) · [Decoded readings](decode_passage.json) · [Bandwidth correction](bandwidth.py) · [Corrected readings](bandwidth.json) · [Checks](test_passage.py)

## The observers and their clocks

Use [the Level 4 path from 4174 to 175](step.md#which-reports-are-compared), release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The deposit supplies the contacts and priorities. The following are simulated follow-ups. Use neutral upper reports among vacancies, zero electric readings throughout and no face updates. Both labels have zero charge. Only the path and its scheduled contacts carry over from the electric-step experiment. A [separate preparation](../row_04/polarized.md) transfers the position comparison to colour markers with a common private answer.

Each holder counts continuing records from release, waits included. Five aligned counts form a sweep. Apply the [inverse priority conversion](../calibration/INVARIANT.md#from-the-recorded-priorities-to-alternating-contacts) to the prepared amplitudes and the forward conversion to the terminal detector. The forward conversion has 11 layers. The actual intervening contacts follow the native priority order. These preparation and detector costs are outside the flight counts. This experiment supplies the continuing records, isolation, phase settings and aligned apparatus.

On a fresh trial prepare a right-moving probe near index 46 and a target near 100. The target is one stationary single or a compact pair. The split control uses two separate singles centred at 84 and 116. The initial product is restricted to the probe on the left and the target positions to its right, then normalized. This is a supplied launch. Its weight before normalization is in the receipt. No reflected wave or scattering coefficient is put into it. Do not record a location in flight.

Two sets of trials without the encounter use the same probe or target alone. At the final count, measure the ordered addresses. In a joint trial call the rightmost report the probe reading and average the others for the target reading. This choice defines the instrument. It makes no claim that a particular stock passed through another. Subtract the corresponding separate-flight means and count **all** outcomes, including those outside the intended apertures. The four entries in `ports` are the two reference means and the two joint means divided by 199. Each is also a binary frequency obtained by accepting index x with probability x/199, choosing a target member uniformly for the target mean.

| Input label d | Matched counts | Target shift in links | Probe shift in links | Inferred q | Compact and separated |
|---:|---:|---:|---:|---:|---:|
| .40 | 445 | −2.30792 | 1.54666 | 3.20973 | .998262 |
| .70 | 380 | −1.53023 | 1.21621 | 3.21095 | .998307 |
| 1.00 | 405 | −1.07568 | 1.42556 | 3.18064 | .995990 |
| .58 | 390 | −1.79406 | 1.25023 | 3.20993 | .998384 |
| .86 | 390 | −1.25857 | 1.29867 | 3.20905 | .997901 |
| .58, separate singles | 390 | −.75944 | 1.32752 | 8.05169 | .002585 |

The final column requires the first two reports within four links and the third at least ten links beyond the second. The single-target trials are retained in the receipt. Two give q slightly **above** the possible one-mode maximum of 4. The decoder leaves the corresponding angles undefined. Even perfect terminal probabilities do not turn a finite packet into a single mode.

## Deriving the collision term in the action

Use the [exact ordered waves](../../research/strings/README.md#direct-construction-from-two-neighbouring-sites). For n target reports take parameters hⱼ = j−n/2+it for j = 1,…,n, with t = 1/2 at rest on the compact branch. The probe has h = 1/2+is. Set d = s−t. In a cell the wave for parameter h has two components 1 and w(h) = (h−1−i)/h and cell multiplier (h−1)(h−1−i)/[h(h−i)]. The aligned half exchange has stay and hop amplitudes a = (1−i)/2 and b = (1+i)/2.

When the two endpoints of an active link are occupied the joint visit fixes them. Subtract the answer from propagating the two singles independently, in their spatial order. The contact difference is

    M(h,k) = w(k) − (a+b w(h))(b+a w(k)) = −i(h−k+1)/(hk).

An ordered sum of the two assignments therefore cancels this difference when the second has weight −M(h,k)/M(k,h) = (h−k+1)/(h−k−1) relative to the first. For neighbouring target parameters M vanishes in the original order. It suffices to sum the n+1 possible insertions of the probe, preserving the target order. Pair adjacent insertions at the active bond touching the probe. Other occupied bonds either satisfy the target identity or act independently on vacant neighbours. Disjoint bonds require no further condition. After the first layer every term translates by one site with the same product multiplier, so the second layer obeys the same equation. This extends the [two-single contact check](../../research/tie_scattering/README.md#contact-and-the-held-reading).

For regular parameters multiplying the successive interchange coefficients cancels all but the ends. At a singular interchange only the limiting outer product is intended. The pair measurements use regular parameters. The relative coefficient of probe-right to probe-left is

    Sₙ(d) = ∏ₐ (id+a)/(id−a),        a = (n+1)/2, (n−1)/2, omitting zero.
    Φₙ′(d) = d arg Sₙ / dd = Σₐ 2a/(d²+a²).

This is an exact mode identity on the alternating extension. To interpret the two outer terms as the incoming and outgoing waves, the other terms must fade as the probe separates. In each interior insertion some target gap spans the separated probe. For the compact pair the ordered gap law has geometric tails, uniformly on the sampled target interval. The coefficients are bounded there for the pair. The finite experiment below tests the transfer to incoming-only packets. It assumes no exact scattering limit on a finite path.

For each component add **Φₙ(s−t)** to the [relative propagation action](../transfer/action.md) across one encounter. If Kₙ(t) is the cell phase, differentiating the product of its n multipliers gives

    −Kₙ′(t) = q(n,t) = n/(t²+n²/4) + n/((t−1)²+n²/4).

This is also the mean of the two [local sign sums](../../research/tie_price/README.md#price-on-the-exact-modes) on that mode. Stationarity of K x/2 − E m + Φ in each momentum shifts the reference centres by

    Δx_probe = 2Φ′/q(1,s),       Δx_target = −2Φ′/q(n,t).

Here x counts links and m counts sweeps. The factor of two converts a cell to two links. This derivative predicts the centres in the narrow-packet limit. For example at d = .70 it gives +1.21101 and −1.52890. Multiplying the component amplitudes by Sₙ across the whole supplied bandwidth improves those predictions to +1.21644 and −1.53049. The receipt compares the normalized outgoing ansatz to the full native release. Its squared-overlap loss is below .001 for all five compact trials. Omitting the collision phase gives losses above .007. These overlaps are simulation checks separate from the address readings.

Thus the two shifts give q_target ≈ −q(1,s) Δx_probe/Δx_target. This needs the independently specified single-probe coordinate and a response depending on s−t. The ratio alone gives a relative scale. For the compact branch at rest the [dispersion](../calibration/INERTIA.md) implies

    E₀ = 4 atan(1/n),       q(n,1/2) = 8n/(n²+1) = 4 sin(E₀/2).

On 0 ≤ E₀ ≤ π this gives the position estimate 2 asin(q_target/4). The first three pair trials span 1.83854 to 1.86375. For errors at most .00001 in each address frequency, the fourth gives [1.84845, 1.87752], allowing for either sign of both shift errors. The separate singles exceed the allowed range by a wide margin. No clipping or choice of an extra turn is made.

## A second detector that reads the phase

Compare the complete outgoing amplitude J with the product of the independently propagated target and probe amplitudes, called F. Map a sorted joint word to its first n addresses on one guide and last address on another. Only this ordered subset of F overlaps J. One realization uses two matched guides on both arms. Put the joint launch and a vacuum on one arm and the separate launches on the other, then reversibly route the rightmost report at the terminal comparison. Calibrate preparation and routing phases and leave no arm mark. Each arm carries the same total inventory for the same number of counts. The plus-port frequencies at settings z = 1, −1, i, −i are

    P(z) = [‖J+z F_ordered‖² + 1 − ‖F_ordered‖²]/4,
    C = P(1)−P(−1) + i[P(i)−P(−i)] = ⟨F_ordered,J⟩.

The omitted ordering contributes to the baseline. A per-guide or per-stock constant cancels. A nonlinear sector price or arm phase could rotate C. A uniform launch in each sector, normalized over all its words, is invariant under every visit and predicts real overlap √[(200−n)/(200(n+1))] by counting the ordered words. Use it to set the relative phase at each delay. This control assumes the same routing phase for all words. Equivalently, use [uniform-reference measurements](outgoing.md) separately in each sector and form the sum numerically. The two-guide controls are supplied detector operations. No such comparison between copies is in the original archive.

In the single-mode limit normalize C to unit phase S. The identity for Sₙ gives

    r(d) = id(S+1)/(S−1) = (n²−1)/(4n) − d²/n.

Fit r = A−B d² on **only** d = .4 and 1, allowing intercept and slope to vary independently. The direct fit gives 1/B = 1.98641 and 4 atan B = 1.86552. At d = .58 the resulting predictions −1.79308 and +1.25078 both pass the [recorded .04-link tolerance](passage_plan.md). The normalized fringe misses by .00281, versus .35053 for the product of two single-target phases. For the split control the distances are .34820 and .00044 respectively. These are different preparations with identical stock counts. The price inferred from only the central wave numbers misses the independent clock outside the stated detector-only errors.

## Correcting for finite bandwidth

The source uses 81 modes per group. For r = −8, −7.8,…,8 add .034 r to the central parameter, multiply the cell-normalized mode by exp(−r²/4) and sum. Shift the origin by the stated even number of links before taking the sum and normalize on the path. At a fixed wave number different target separations retain their exact relative amplitudes.

For a continuous envelope specified per unit t, changing variables to K and taking the squared Fourier norm gives weight exp(−r²/2)/q(n,t) per t. The [corrected fit](bandwidth.py) averages (A−B d²+id)/(A−B d²−id) over the two source grids with d replaced by each difference of labels. It includes the known probe factor 1/q(1,s) and first holds the narrow target Jacobian constant to avoid specifying its order. Restoring that factor at the inferred order changes the angle by less than .0000005. This quadrature approximates the finite scattering experiment. It is not an identity for a truncated packet.

Fit only the phases of C on the same two settings. This gives A = .374982, B = .499903, effective order 2.00039 and **1.854281 radians per sweep**. The order is continuous in the fit. The two-stock target is known to the preparer. The fit does not use a target clock frequency.

| Check | Prediction | Observed | Absolute complex error |
|---|---|---|---:|
| Fifth speed .86, 390 counts | −.995256 + .010654 i | −.995168 + .010553 i | .000135 |
| Original central-mode formula, same test | −.999922 + .012472 i | Same observation | .005127 |

The [fifth forecast](passage_plan.md#fifth-speed-after-the-bandwidth-correction) uses the full complex amplitude. It was fixed after the earlier observations, including the first clock discrepancy. The compact and split trials at .58 were reserved for the earlier test. The corrected fit's agreement at .58 is retrospective.

As a separate forward check, supply the known order n = 2 and use A = 3/8 and B = 1/2 directly, keeping the same target-weight approximation. Without training on any collision the five [complex errors](bandwidth.json) are below .000684, including .0000913 at d = .86. This retrospective check tests the action given the preparation. Only the fitted inverse comparison asks what order and stationary frequency the observations would suggest.

## Independent stationary clock and precision

Use indices 98 to 103, holders 4926, 4927, 4925, 4922, 4901 and 4909. Take the normalized compact mode at t = 1/2 and a normalized uniform reference on their fifteen pair placements. Combine reference plus z times mode with the same four settings, supplying each normalization. On fresh copies ask whether 4925 and 4922 both report an upper at release and after five counts. Multiply each rate by its squared input norm, weight by conjugate z and divide the sum by four. The ratio of the two complex readings gives the sweep multiplier. The local window contains all predecessors of the central coincidence in two aligned layers. Its uniform reference need only be uniform there. The [measured multiplier](passage.json) is −.28 − .96 i. Its negative argument gives **1.85459044** radians per sweep. Interchanging the reported times reverses the sign and leaves both collision fits unchanged. It tests a local stationary mode. The actual moving comparison uses a packet of nearby modes and has its [own clock](packet_clock.md).

With absolute probability errors of .0001 on calibrated complementary ports, each complex fringe changes by at most 2√2 · .0001. The clock angle error is at most .003775 with exact launch weights, using the arcsine of the error disk at each stop. The original single-mode fit gives [1.86463, 1.86641], disjoint from the clock interval. The finite-band fit gives [1.85336, 1.85520] for the inferred central frequency under this detector budget.

For the latter interval let Z be the quadrature prediction, F = Im(Z conjugate C) at each training speed, and J the two-by-two derivative at the numerical solution. On the parameter square of radius .001 the code bounds the first and second derivative row sums of Z by 3.938 and 17.478. For each grid point use derivatives of the fraction with respect to R = A−B d², of magnitudes 2|d|/|R−id|² and 4|d|/|R−id|³, and factors 1+d² for parameter variation. The minimum denominator uses max(0, |R|−.001(1+d²)) in its real part. The frozen inverse map x ↦ x−J⁻¹ F(x) has Lipschitz bound .01849 for the allowed port errors and maps the square into itself. The solution moves less than .000287 in either parameter, on the same phase branch. With the fifth derivative bound 4.05 the combined fifth uncertainty plus residual is below .00159, within .002. The calculations use numerical inequalities with margins and test all sixteen extreme training error directions. The bounds exclude launch errors, pulse-model bias and clock transfer to a different guide.

## What has been weighed?

The measurable result is a **relative stationary frequency inferred from a collision**, verified on a supplied compact family. It remains possible to add any common rest price per stock. The high branch has negative phase curvature at zero momentum and the [separate high singles](pair_inertia.md) have the same signed recoil curvature. No physical conversion of this frequency to an absolute rest mass follows. The probe, clock and contact comparisons all concern the same registered rule. Their extension to the charged nine and its companion needs a new derivation.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
LDC_ROOT=../large-defect-collider .venv/bin/python -B -W error -m "$m.passage" --mounted
.venv/bin/python -B -W error -m "$m.decode_passage"
.venv/bin/python -B -W error -m "$m.bandwidth"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_passage"
~~~

Omit `--mounted` and `LDC_ROOT` for deposited inputs and the verified half-exchange coefficients. The Collider replay checks the pinned WebAssembly electric columns and geometry. The script implements the registered flight in the ordered one-, two- and three-report spaces.
