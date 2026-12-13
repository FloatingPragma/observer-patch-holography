# A binary check on the new supplier route

**Three independent launches can copy the compact triple’s signed phase at both seven and fourteen local counts.** In one case even the extra half-layer comparison agrees. At count fourteen the probability of at least one odd exchange sign is **.13894** for the truncated triple and **above .9823** for both alternatives. The same sign detector still distinguishes those preparations when the matched phase ratios agree.

[Priority replay](guide_alias.py) · [Probabilities and addresses](guide_alias.json) · [Independent detector check](guide_alias_test.py) · [Two exact phase aliases](../transfer/alias.md) · [Guide selection](guide.py) · [Enrolled route](guide.json)

## Which observers compare records?

The [acquisition](receipts/level202-r13952/manifest.json) uses release `20261203-electric-seams-v1`, seed 2026120202, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The 2,049 holders start at index 9,000 on the recorded supplier route, beyond the previous radius of 7,904. The replay checks the deposited selection SHA-256 `03da570cecff0870e8c4b8ed02ee70b4f415cac409acfd4016a63592fd3b1ac3` and rebuilds its schedule. The source contributes addresses, contacts and priorities. These are **prepared v4 comparisons** with neutral uppers, vacancies, zero field and all other contacts held out. They do not occur in observer 0’s acquired stream of initial loads.

Index the guide from zero. Holders 1026, 1034 and 1042, at native offsets 1375516535, 1375516619 and 1375516453, compare the probability that all three answer upper. Use their own counts from release, including waits. A sweep takes seven counts. The [alignment](../calibration/INVARIANT.md#from-the-recorded-priorities-to-alternating-contacts) D takes 40 layers. Supply D† at preparation and D as a terminal analyser. These operations and the detectors are outside the free count. All comparisons use fresh copies.

Use the [previous four phase settings](../transfer/alias.md#finite-check-on-the-registered-guide) with the uniform reference on all triples in the preparation window. For a normalized trial v and reference u, combine probabilities from the four normalized launches u + z v at z = 1, −1, i, −i. Sum each probability times the squared launch norm and the conjugate of z, divide by four and take ratios to the initial comparison. Compare the initial triple moved two sites right, the triple one site right after one extra even analyser layer, and the same unshifted triple at counts seven and fourteen. These read the cell phase, glide and two sweep ratios.

On copies of v alone compare idle with full exchange on each even-starting pair after D. Combine the returned signs into one bit by asking if any was odd. Since all pairs are disjoint the probability is one minus the squared norm after applying every even projector (I+S)/2. This is a terminal comparison. No earlier sign measurement disturbed the preparations.

## Why two more holders matter

First transfer the existing 22-site test to guide indices 1024–1045. The three independent singles occupy separate six-site windows beginning at 1024, 1032 and 1040. The same apparent cell and one-sweep phases recur for all three preparations. At the second sweep the three magnitudes of the discrepancy |ratio₂ − ratio₁²| are .35324, .92425 and .32114. The initial aperture does not cover the second comparison’s predecessors.

In the aligned description an even output at j after one sweep reads indices j−2 through j+1. After two sweeps these extend from j−4 through j+3. The three intervals are disjoint and cover 1022–1045. Extend the truncated triple and uniform reference over those 24 holders. For the independent launches populate **all eight** positions of each respective interval with its original wave, then normalize. Contact turns between different intervals cannot lie in these two-sweep predecessor cones. This argument concerns the three selected outputs. Other readings can see interactions. It does not require any clipping during release.

The extended comparison gives Z = −.2+.979796i, λ = .971151−.238465i and λ² = .886269−.463172i on every preparation. The second residual is below 10⁻¹² throughout. The glide is .720908+.693031i for the triple and second split. Its sign reverses for the first split. Their absolute arrival probabilities differ. Only the specified ratios agree.

| Extended launch | Any odd at release | Seven counts | Fourteen counts | Fourteen, omit terminal D |
|---|---:|---:|---:|---:|
| Truncated triple | .106370 | .163600 | .138935 | .127868 |
| First split | 1 | .965576 | .982627 | .934407 |
| Second split | 1 | .967533 | .982341 | .935022 |

Removing the terminal alignment changes the readings. Even the unaligned flags still separate these cases. A probability threshold of .5 tolerates absolute errors up to .32 on all displayed flag readings. For the phase comparisons the initial reference exceeds .00042. With exact launch weights, absolute errors ε in each position probability give complex ratio errors at most 4ε/(.00042−2ε) for the unit ratios. These are resolution requirements for the calculated probabilities.

## Direct priority calculation

The replay applies D†, the original local priority order zero, one or two times, then D and the specified terminal operations. It retains every possible occupied site. For each disjoint layer extend the current support interval by one on each side where an active pair crosses that end. A pair of vacancies stays fixed. Induction certifies the resulting interval, even without relying on cancellations. The extended launch reaches at most 1011–1055 after D†. The complete computation fits inside **996–1069**, including the detector. There are only 64,824 triples on these 74 holders. The [test](guide_alias_test.py) checks the full reachable sets and independently propagates the aligned trial. It recovers the probability of no odd sign by grouping alternatives with the same load on each pair, summing their amplitudes and dividing each squared magnitude by its group size.

The experiment checks two specified split controls over two sweeps. The [infinite-guide sign bounds](../transfer/alias.md#one-extra-binary-record) concern exact modes. Assigning a conserved breakup cost to a packet uses a [different comparison](threshold.py). These terminal flags provide no conversion to work, mass or an observer’s speed.

    m=model.candidate_laws.reciprocal_seam_v4.openwave.slice202
    .venv/bin/python -B -W error -m "$m.guide_alias"
    .venv/bin/python -B -W error -m pytest -p no:cacheprovider -q -o consider_namespace_packages=true --pyargs "$m.guide_alias_test"
