# Can three compact groups fly apart and remain intact?

**At seven successive sweep boundaries on fresh launches, three separate packed triples cannot be the majority outcome on average.** The mean probability is below .490 on N and .460 on P for any starting age before A. No addresses or trajectories are fixed. Allowing wider groups instead permits a supplied trial with certain separation throughout. This distinction matters for a binding test.

[Return bounds](three_returns.json) · [Calculation](three_returns.py) · [Native and scalar checks](test_three_returns.py) · [Earlier maximum-gap test](tagged_budget.md)

## 2a · What the holders compare

Take the [same charged releases](tagged_open.md) on the [457 named holders](front_gap.json) at Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are simulated follow-ups. Park 1557807087, the exterior and the faces. Number the 456 mobile places from 1557807085 to 1557806862. Keep every registered contact and electric write. Count continuing records including waits since release. Start the two low lines or any mixture or superposition on places 446…455 before A. No pulse, copy or feedback follows.

At a separately chosen stop read the nine occupied ranks. Require three consecutive triples with two positives and one weak member apiece, and even exchange on each ordered positive pair using the [terminal sign comparison](collective.md). Each triple occupies three consecutive sites. Require at least 24 vacancies in each internal gap and 22 vacant places at each wall. Pool all orders of the three charges and all weak positions. These apertures were selected after exploring the bounds. The 22-place guard restricts the reported outcome only. No contact is cut.

Choose any nonnegative n. On independent copies stop after 7(n+j) counts for j = 0,…,6. Each stop includes every failure. The bound on the seven equally weighted probabilities holds on **every input with this inventory**. It also bounds the long-run upper mean at this sweep phase by partition into seven-stop windows. There is no inference of a particular path between readings.

## 1 · A return without a detector during flight

Let S project onto the whole answer and F denote one A…G sweep. To bound a return S Fᵏ S for k = 1,…,6, propagate from one successful end forward and the other backward, splitting k into two parts differing by at most one. Each half requires at most 21 visits.

* Starting at each possible packed address, expand the two ends whenever a contact can take a member outward. The [priority check](test_three_returns.py) finds a maximum excursion of 11 sites in either direction, with interval widths at most 20 forward and 23 backward. A stay is always allowed in this support calculation. Thus in each half there are always at least two intervening vacancies, and neither wall can be reached.
* Positive exchange within one even pair is trivial. Other turns transport the colour with its occupied rank among positives. The three even factors may be entangled. At the meeting of the two calculations the groups are determined by occupied rank. Distinct minority positions cannot overlap. This uses no intermediate projection or rule suppressing a subsequent contact.
* In thirds of charge, write e for the field entering one group. Its three charges are 1,1,w in any order with w = 0 or −3. The entering field for the next group is e+2+w, independent of this order. Let Δᵢ be the change of the squared field across occupied site xᵢ. Summing the electric squares by parts gives −Σ xᵢ Δᵢ in units of 1/108 for the whole mobile path, with right field zero. The fixed companion contributes a common phase. Each group's share uses its own entering field, so this accounts for the energy across the gaps as they move.

Consequently each fixed-order return is the restriction of a tensor product of three return matrices. For one group retain the three occupied positions and which holds the weak member. Use the full [registered generator](../../dynamics.py) on every visit. The width 23 table contains every interfering alternative on either half. Restrict the packed starting and ending addresses of rank group j = 0,1,2 to

    22 + 27j ≤ start ≤ 453 − 22 − 27(2−j).

Dropping the remaining joint spacing constraint for the matrix norm only enlarges the bound. The norm of the return is therefore at most the product bₖ of the three individual upper bounds. This permits arbitrary translations, intermediate deformation and relative phases.

## From amplitudes to seven independent readings

Stack the seven maps S Fʲ. The diagonal blocks of the stack times its adjoint are identity on success. Off-diagonal blocks are returns or their adjoints and do not mix minority positions. In each order the quadratic form is bounded by the seven-by-seven matrix with diagonal one and entry bₖ at distance k, acting on the seven component norms. The largest eigenvalue divided by seven bounds the mean probability. The [receipt](three_returns.json) lists products in minority order first, middle, last and increasing sweep lag. The one-sweep bounds are below .519. At six sweeps they are below .353 on N and .188 on P.

The check uses banded Cholesky on c²I−X†X for each single-group return X. The calculated residual row sum is below 10⁻⁹. Allow an additional 10⁻⁵ operator error on each assembled Gram comparison, including residual evaluation. Adding .0001 to c covers this allowance on every recorded bound. The final seven-by-seven check uses rational elimination on the rounded-up products. With another .005 absolute probability error per stop over preparation, timing, implementation and sampling, the ceilings are .495 and .465. This is a required accuracy, without a claim of achieved sampling precision.

## A control using the unchanged law

At the middle stop specify packed triples starting at 72, 203 and 367 with the same charge and sign answers. Supply their preimage under three sweeps as the launch at n = 0. By the very same expansion bounds, **allowing each triple up to 23 sites including its holes** gives certainty at all seven stops. The gaps, end guards and signs remain unchanged as requirements. This control needs a different preparation. Holding all exchanges with only electric waits would also retain a packed input with certainty.

The result excludes dominant free dissociation into this precise compact channel. It leaves wider fragments, screening, near-wall outcomes and other breakup channels open. The freely spreading control explains why the exclusion alone cannot establish a force. Neither an absolute rest energy nor a breakup price follows. The [OW-04 proof](../row_04/SCOPE.md) concerns a separate equal-charge marker.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$m.three_returns"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_three_returns"
~~~
