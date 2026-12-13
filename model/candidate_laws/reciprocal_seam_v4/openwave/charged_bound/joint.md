# Can the two outside exchanges tell whether the group stays together?

**Yes, for a specified aperture and a finite release.** On the [thirteen-holder launch](README.md#a-measurement-on-the-guide), compare each outside exchange sign with the charge at the other end of the group. Also compare the two signs together. From these records and the initial compact fraction alone, predict the chance that all four fit in some seven consecutive holders at every matched count. Its minimum through count 84 is .711015. Changing only the colour signs brings the final fraction down to .039708.

[Calculation](joint.py) · [Comparison records](joint.json) · [Independent checks](test_joint.py) · [Registered signs](../../SPEC.md#switching-contacts) · [Limits of an additive correction](moment.md)

## What the observers compare

Use the [Level 202 guide](../slice202/guide.json), radius 13,952, seed 2026120202, release `20261203-electric-seams-v1`. The [manifest](../slice202/receipts/level202-r13952/manifest.json) has SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The guide has SHA-256 `03da570cecff0870e8c4b8ed02ee70b4f415cac409acfd4016a63592fd3b1ac3`. The archive supplies the addresses and priorities. These are calculated follow-ups on supplied coherent preparations with all guide contacts enrolled, zero exterior, stocks 1, 2, 3, 5 and vacancies elsewhere. Each holder counts its continuing records including waits from an aligned release. Repeat the seven matchings in order. Every measurement is terminal on a fresh copy.

At the beginning and end of one matching use the same contact list. Compare the unordered pair of charges on each active contact and the charges at idle holders. These coarse readings commute with all the active exchanges. Preserve coherence within each pair. In particular, resolving the location or the signed moving link before reading its exchange sign could erase the signal. The signs require calibrated interference with the full exchange including its electric write. Comparing the two signs on one copy requires two disjoint such meters. Repetition, alignment and these instruments are supplied.

The coarse report determines which outside positions can move. An end is mobile when its outermost occupied contact has one stock and a vacancy. Its charge q is +1 or −3 in thirds. Set B to one for occupancy of the inner seat of that contact, zero for the outer seat. At a fixed end use the actual outside position. Let D be the largest possible distance in guide steps between the extremes, taking the outer seat of every mobile end. Then the occupied diameter is D minus the sum of the mobile B values. The compact event requires that diameter to be strictly less than the width W.

## Exact comparison for one matching

Use O = (I−S)/2 for the odd outcome of a full exchange, g = π/4 and A = 216g. At either mobile end the link carries ±q when outside and zero when inside. This follows from the signed prefix and total charge zero. Moving this stock changes just this link. On the coarse alternative the [local generator](../../SPEC.md#the-local-comparison) on that pair is

    q² (1−B)/108 + 2g O = q² (1−K)/108,    K = B − A O/q².

Every other term commutes with K, including the electric prices of inactive links. Thus K is conserved for this matching. The two K operators on different ends commute. This argument allows arbitrary interior exchanges and arbitrary correlations between the ends.

Write F(B) for the compact indicator. Only the following cases can change it. Put Y = O/q² on each mobile end. The last three columns give weights to average over **all** trials, assigning zero on every other case.

| Mobile ends | D | F(B) | Left | Right | Joint |
|---|---:|---|---|---|---|
| Left | W | Bₗ | Yₗ | 0 | 0 |
| Right | W | Bᵣ | 0 | Yᵣ | 0 |
| Both | W | Bₗ + Bᵣ − BₗBᵣ | Yₗ(1−Bᵣ) | (1−Bₗ)Yᵣ | YₗYᵣ |
| Both | W+1 | BₗBᵣ | YₗBᵣ | BₗYᵣ | −YₗYᵣ |

Use the same polynomial with K in place of B. Its expectation is conserved, even though its values can lie outside the probability range. Expanding F(B)−F(K) proves the following identity for the compact probability P, with Δ denoting end minus beginning on this matching.

    ΔP = A (Δ⟨Left⟩ + Δ⟨Right⟩) + A² Δ⟨Joint⟩.

Each column uses commuting outcomes. No column resolves a sign and the seat on that same pair. At a switch, evaluate the next comparison on copies stopped at the same count, with the new list of contacts. The changes of P telescope for any order of disjoint matchings. No cross-switch conservation of K or of the generator is required.

## Held charge comparison

Set W = 7. Take the [same symmetric amplitudes](README.md#choosing-a-launch-without-fitting-the-flight) centred on holder 1375516533 at guide index 1025. Each trial has P(0) = .841292. Use only that launch value and the before and after columns in the [receipt](joint.json) for the reconstruction. Independently compare the four final charge locations on fresh copies at each of the 84 stops.

| Phase per site and colour signs | Minimum after launch | Count of minimum | Predicted P(84) | Direct P(84) |
|---|---:|---:|---:|---:|
| π/8 symmetric | .711015 | 31 | .765144 | .765144 |
| π/8 alternating | .031452 | 80 | .039708 | .039708 |
| π symmetric | .007402 | 81 | .007580 | .007580 |

All 252 comparisons agree within 2 × 10⁻¹⁰. At each seventh stop the direct calculation also agrees with the [earlier receipt](bound.json). Dropping the joint column gives −1.571 for the first final prediction. This shows the failure of that truncation. The following control tests whether the missing records actually distinguish preparations.

## Two launches that agree on the mixed readings

Use guide indices 1017 through 1024. The first matching includes 1017–1018 and 1023–1024. Put colour 1 on the left pair and 3 on the right, with stock 5 at 1021 and 2 at 1022. The two middle occupied holders wait and 1019–1020 compares two vacancies. The two mobile pairs have D = W = 7. Order each pair as outer, inner. Let X exchange the two alternatives and set

    u = exp(−i [g(I−X) + diag(1/108,0)]),
    c = (u† X u)₀₁,    z = i conjugate(c)/|c|.

This uses the registered contact before reading either terminal charge. On each copy choose t = ±1 equally and supply the product of (1,tz)/√2 on the left and (1,stz)/√2 on the right. Use s = +1 for parallel and −1 for opposite. Compare the mixtures without a record of t.

All four charge patterns initially have equal probability. The one-end marginal is uniform at both stops for every basis. Initially either component gives a fair seat reading. Afterwards either component gives a fair sign reading since Re(cz) = 0 and u† X u is traceless. Thus both tables of sign versus opposite seat are uniform at both stops. Even the outgoing two-sign table is uniform. The incoming odd/odd probability is (1+s Re(z)²)/4. The formula above now needs just that one distinguishing frequency.

| Mixture | Incoming odd/odd | Outgoing odd/odd | Predicted compact | Direct compact |
|---|---:|---:|---:|---:|
| Parallel | .250008687 | .250000000 | .500000000 | .500000000 |
| Opposite | .249991313 | .250000000 | 1.000000000 | 1.000000000 |

The last value rounds to one. The exact prediction is 3/4 − s A² Re(z)²/4. The joint sign frequency distinguishes these preparations at absolute errors below .000008 each. This is a separation for the listed readings. Resolving the preparation variable, measuring another phase basis or simply comparing the final two charges changes the available information.

## Precision and scope

If the initial compact fraction and each of the three weighted means before and after every comparison are known to absolute error ε, the worst error after n counts is at most [1+n(4A+2A²)] ε. For the one-count contrast ε = 10⁻⁶ gives less than .059 per prediction. For 84 counts ε = 10⁻⁹ gives less than .0049. This demanding precision concerns the indirect inference. Direct compact fractions at ±.01 already distinguish the releases. The numerical tolerances describe the calculation only.

This is a mixed charge and interference reading of finite retention by the screened quartet. The result does not restore the [neutral velocity law](moment.md), establish an isolated unit charge or determine the work needed to break the group apart. There is no inference of absolute rest energy or indefinite survival. The separate terminal copies do not give the chance of staying compact continuously in a monitored history.

The [tests](test_joint.py) compare every quadratic-form entry on both colour sectors of a six-holder path for two widths and two matchings, using full labelled generators. They also restrict the registered eight-holder calculation to its four accessible words to check the two mixtures. To replay from the RER root run

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.charged_bound
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m "$m.joint"
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_joint"
~~~
