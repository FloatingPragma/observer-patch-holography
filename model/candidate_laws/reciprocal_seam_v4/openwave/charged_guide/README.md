# Can three positive charge reports travel together?

**Even optimizing the preparation, at count 84 the probability of finding all three in any seven consecutive holders is below .251 on this trial.** The seven can be chosen after seeing the reports. The negative return also moves. Increasing the aperture to seventeen permits more than .89, so the result concerns a specific size and time.

[Calculation](charged.py) · [Terminal probabilities](charged.json) · [Independent small-sector test](charged_test.py) · [Registered comparison](../../SPEC.md#the-local-comparison) · [Source path](../slice202/guide.json)

## What observers compare

Use a fresh copy of the [2,049-holder guide](../slice202/threshold.md#start-with-a-measured-route). The Level 202 route and priorities come from release `20261203-electric-seams-v1`, seed 2026120202, [manifest](../slice202/receipts/level202-r13952/manifest.json) SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. Guide index zero is route distance 9,000 from observer 0. This is a calculated release on that route. The archive supplies neither the launch nor its terminal readings.

Put singles 1, 2 and 3, in any amplitudes on distinct sites, within indices 1023 through 1027. Place the lower at 1200 on the right, or 850 on the left in a separate experiment. All other sites are vacant. Use zero exterior, the signed prefix charge in thirds on each forward link, and the opposite reading at its other end. Thus the three positives sum to +1 elementary charge and the free lower balances them. The exterior of the path stays fixed. Every contact on the path is enrolled, with no pinning of any of the four stocks.

Repeat the raw priority order twelve times. Each holder counts seven continuing records per sweep, waits included, from the agreed release. At the selected stop compare signed charges. The three positive replies in increasing guide order give x₁, x₂, x₃. Fit in W sites means x₃ − x₁ < W. Moving beyond the launch additionally requires x₁ > 1027 on the right trial or x₃ < 1023 on the left. There is no observation in flight, tracking of individuals or division by the chance to move.

| Terminal event at count 84 | Maximum with return right | Maximum with return left |
|---|---:|---:|
| Fit in three sites | .026595 | .025566 |
| Fit in five | .130446 | .109748 |
| Fit in seven | .250670 | .213574 |
| Fit in seven and beyond launch toward return | .121669 | .085288 |
| Fit in nine | .401859 | .340951 |
| Fit in seventeen | .898187 | .896700 |

Each row optimizes independently over all 60 input amplitudes. Values are rounded numerical probabilities. A zero-release control passes the five-site and larger apertures with certainty. At count 84 the lower itself has left its starting holder with probability .899788 in either trial. No end of the guide can have reflected a signal.

## A control with identical initial sharp readings

At holders 1375516541, 1375516533 and 1375516535 (indices 1024–1026) use all six colour assignments with equal positive amplitudes, then with signs given by permutation parity. Every sharp initial charge, electric and colour probability agrees. The exchange of two occupied neighbours has sign +1 or −1 respectively. After paying the same electric price the corresponding factors are 1 and −i. This changes the later charge probabilities under the same rule.

With the lower to the right, both preparations give .281296 for three consecutive reports at count seven. At count fourteen the symmetric launch gives .1325 and the alternating launch .0227. The left trial also separates the probabilities by more than .10. Absolute errors below .05 on each terminal frequency resolve both contrasts. This is a charge-only detector of the preparation difference. The alternating launch still pays electric interactions.

## Why the calculation covers all colour assignments

Propagate the extreme possible sites of the occupied intervals, allowing each matching to extend them by one wherever an outer contact is active. Through count 84 the colours lie within 1003–1047 and the lower within 1173–1220 or 824–877. The supports stay disjoint. For a lower at y, summing squared prefix readings gives the exact electric price

    right   108 V = (x₂−x₁) + 4(x₃−x₂) + 9(y−x₃) = −x₁−3x₂−5x₃+9y
    left    108 V = 9(x₁−y) + 4(x₂−x₁) + (x₃−x₂) = 5x₁+3x₂+x₃−9y.

Hence the lower evolves independently up to this stop. Changing its side changes the initial electric readings near the colours. There is no signal from a distant choice during flight. Translating just the triple toward the lower one site reduces the price by 9/108. Holding its centroid fixed while moving the two outer ranks outward one site also reduces the price, by 4/108 on either trial. This exact second comparison is available from the shared link squares. The electric term alone favours opening that gap. Exchange and switching still contribute to the dynamics. The [neutral sign bound](../slice202/threshold.md) has no automatic extension here.

For a colour and a vacancy the rank stays fixed. Let d be that rank's coefficient in V and g = π/4. Use the block

    diag(1, exp(i d)) exp(−i [g(I−swap) + diag(0,d)])

in left, right order. The prefactor removes the outgoing electric phase. Restore exp(−i V) once on each output after the disjoint contacts, including waits. This factors the exact local generator since moving one rank changes only its own linear term. Use the same formula on the lower.

The six permutations of distinct colours carry the regular representation of the permutation group on three letters. Exchanging neighbours acts on rank slots. This representation splits into the symmetric and alternating lines and two copies of the plane perpendicular to (1,1,1), with the copies acting identically. Charge readout ignores the internal order. For each block propagate every launch column, retain the rows of the event in a matrix K and take the largest eigenvalue of K†K. This maximum is attained by its eigenvector, bounds mixtures by linearity and allows entanglement of position and colour. There are ten position triples, giving matrices of size 10, 10 and 20 with the last repeated. The receipt lists these three maxima. Its separate sharp-launch arrays list symmetric, alternating, smaller and larger plane readings in that order. Width is x₃−x₁ and displacement is the mean position minus 1025.

The reduction and support are exact. Numerical evaluation uses double precision. The test independently exponentiates the full 60-word generators on a small asymmetric path at both incoming fields and checks all 60 eigenvalues of a position test against the reduced calculation.

## Scope

For [OW-13](../row_13/README.md) this limits how compact these charged launches can remain even if the initial phases are chosen to help. It leaves wider preparations, other stocks and a calibrated breakup threshold open. These three equal positive charges do not establish the required flavour identifications. For [OW-14](../row_14/README.md) a charge aperture can distinguish the preparations, but no neutron comparison or mass ordering follows. The release supplies counts and path distances without an SI conversion.

Run from the RER root.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.charged_guide
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m "$m.charged"
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.charged_test"
~~~
