# Could one round of joint readings supply the horizon entropy?

A receiver who collects **every** primary sign and terminal material and clock click on a fixed preparation has less than 0.400352 nats per owner available to distinguish messages under the sampling conditions below. The proposed quarter area requires **0.40774206035**. Even counting the exact exposures on the registered Level 202 reporting core gives an upper bound of 0.381601 on that aperture. Giving the senders repeat access on matched copies can reverse the comparison. Which records observers can renew and retain matters.

[Question](DESIGN.md) · [Numerical certificate](readings.json) · [Acquisition and bounds](measure.py) · [Finite decoding inequalities](Terminal.lean) · [Capacity premise PR-105](../../../../../../docs/registers/OBSERVABLES.json) · [Public capacity theorem](../../../../../../paper/tex_fragments/PUBLIC_RECORD_CAPACITY.tex)

## What observers can compare

Use the [coupled acquisition](../../../coupled/coupled_run.cpp#L177) and [sharp electric comparison](../../../coupled/electric_run.cpp#L113) of release `20261203-electric-seams-v1`. The Level 202 radius-7,904 manifest SHA-256 is `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The complete 80-owner pilot uses the registered run index `dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a` and checks every grant against the stored primary rows. It has three strict births and fourteen grants. Both kernel hashes, the reporting census, the pilot and the decompressed detector table are checked before calculating.

Freeze the initial loads, held sharp charges, offers, priority, grant identities and physical charts. Allow the two ends of each strict birth to contribute **one freely selected bit** jointly, even though they cannot direct its random outcome. The sharp idle outward and return records follow from those signs and the fixed charges. Grant each successful sibling source its own selection among all 157 trials. This deliberately gives the sender more control than replaying one seed. One granted route at most uses each four-sibling family. No setting or choice of route encodes a further message.

Pool both material returns, their analyzer labels and the four port-zero hand clicks from fresh matched cohorts. The sender chooses the trial before an independent uniform analyzer draw. On a held stock the analyzer is one of 24 blades. Charge dephasing makes the last two fair. On a formed pair the two axes are independent three-way choices. Conditional on them the informative bits are the two agreement readings. The first pointer in each arm is an independent fair sign. Away from the formation route a non-Z held axis erases the correlation. Replacing these outputs by fresh fair signs simulates this case from the more informative formation route. Other independent collar records can be generated locally. They do not increase decoding success.

The analyzer, two arms, primary comparison and hand preparations use the **fresh-cohort probability law**, with their indicated conditioning. Neither local marginals nor deterministic hash streams prove this joint law. The result is conditional on that calibration. We do not condition the material experiment on a sharp sign from the same copy. Appointment keys, seed and trial index are not measurements. The first comparison excludes the exact count of commanded exposures. The second gives it to the decoder. No conversion of an appointment to cosmic time is used.

## A finite bound for every joint decoder

Let K(y|x) be the joint probability of output y for input x. Allow a randomized decoder dₓ(y) with sum over messages at most one. If each of M messages succeeds with probability at least s, summing the successes gives

    M s ≤ Σᵧ maxₓ K(y|x).

For the first comparison use a sharper inequality. Choose a positive reference q of mass at most one. For each possible input bound the moment

    Σᵧ K(y|x) [K(y|x)/q(y)]^(1/4) ≤ b.

The part where K/q exceeds t⁴ has probability at most b/t. Everywhere else K ≤ t⁴ q. Choose t = 2b/s. Summing the retained successes gives **M (s/2)⁵ ≤ b⁴**. The bounds multiply under fresh draws because each next conditional sum is bounded for every past output. A sharp bit contributes 2 to b⁴ with the fair reference. This covers deterministic codebooks with feedback and their random mixtures. It also bounds any further processing of these outputs. A requirement of successful readback after every continuation in particular requires success on this comparison if it is an admitted continuation.

For each chart and analyzer we use a reference product of the joint material and hand distributions, each averaged evenly over the four exposure classes, then evenly over trials within a class. Include the analyzer with its actual probability. The program checks all 120 signed charts and 157 trials. It pads joint probabilities by at least 2⁻³², more than the binary64 error of four products on [0,1] and of the enclosed hand inputs (below 10⁻¹⁴ per input). It uses positive integer subprobabilities for q and rounds each fourth root upward by integer arithmetic. The largest certified b⁴ is 1.216532 or less for held stock and 1.231464 or less for formed stock. An analyzer chosen by the sender would require a different calculation.

For C = 20·4²⁰² owners there are at most C/2 strict births, since either endpoint settles as a single and cannot enter another birth. There are at most C/4 grants. At s = 0.99 the result is

    log M / C ≤ log(2)/2 + log(1.24)/4 + 5 log(2/s)/C < 0.400352.

This transfers to the fixed whole sphere by the local grant and birth rules, without extrapolating a measured slice density. The proposed rate needs an extra channel. For example, even a noiseless additional transcript with J possible values requires log J / C above 0.00739 under the same assumptions. Append the transcript to the decoder and sum the truncated bound over its J values. This allowance can cover correlations with the original output.

## Giving the decoder an exact count

The outward and return counts together reveal a single class, 0, 1, 2 or 11, once the chart is known. Conditional on that class the hand probabilities are fixed. Sum the largest material probabilities separately for the four classes and the four two-arm outcomes, allowing any fixed analyzer. The largest sum is below 7, including all charts. For the registered reporting core count every strict birth even in the halo and use exactly the 16,915,901 core grants. The upper rate is

    [4,107,926 log 2 + 16,915,901 log 7 − log(0.99)] / 93,721,681.

This is a bound for that census and pool. It cannot decide the entire sphere with counted exposures.

## Controls that exceed the proposed rate

Copying the 157-valued trial command would give 0.9126 nats per core owner. A more physical countercheck with **no copy of the command** uses ten trial choices fixed across charts 30 and 31. Each pair differs by at least 0.004433 in some joint analyzer and click probability, for either stock type. The formed comparison uses only a Z,Z analyzer and one of the two agreement bits. The receiver compares the empirical frequencies with the ten signatures in maximum norm. With 5,910,991 independent repeats per grant, the chance that any of at most 48 frequencies at any grant misses by a third of that separation is below 0.01 by the two-sided Hoeffding and union bounds. Hence on an enlarged repeated interface the code gives at least **0.415595** nats per owner with 99% joint success. This is a sufficient finite construction, not a batch of simulated observations. It does not supply the repeated preparations or prove their persistence.

The [earlier sharp test](../direct_horizon_code/README.md) omitted these terminal arms. The [late field measurements](../late_inverse/README.md) access further observables. No result above bounds all other public records, singles with selectable initial charges, reusable detectors, or an observer's actual physical horizon. The supplied area calibration and identification with that horizon are still needed for [the vacuum implication](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean).

Run `python3 measure.py --check` from this directory with NumPy and mpmath. Check the Lean files from the repository's Lean directory using `lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_28/terminal_capacity/Terminal.lean` and the analogous `drift_inverse/Drifts.lean`.
