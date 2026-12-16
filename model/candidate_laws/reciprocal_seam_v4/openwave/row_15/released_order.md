# Can the last holder predict which release costs more?

**Yes, for the duration response on this guide.** Holder 1557806862 needs only its charge frequencies at writes 16 and 20. Two preparations with identical initial charge, occupancy and single exchange reports give opposite orderings much later. Even fixing the probability of the conserved symmetric outcome leaves a reversal. The comparison includes the companion cut and every active visit price. [Switching work](../../SPEC.md#switching-contacts) is a separate measurement. Neither reading assigns either group a rest mass.

[Replay](released_order.py) · [Predictions](released_order.json) · [Checks](test_released_order.py) · [Two-frequency proof and error bound](ReleasedOrder.lean) · [Original vacancy](other_end.md#what-if-the-far-end-is-vacant) · [Charge profiles](../row_14/mobile_charge.md)

## 2a · One end detector, fresh copies

Use the eleven holders of the original vacancy experiment on Level 202, radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Only the contact path and priorities come from the archive. The following are simulated follow-ups with supplied isolation, preparation and detectors. The newer radius 13,952 catalogue is a different run.

Keep the parked upper for N or lower for P at 1557806145 with its electric cut. On the ten positions beginning at 1557806147, use the same lowest [held nine](nine_meter.md) with a vacancy added on the right. Retain its amplitudes over charge layouts and five colour directions. In each layout there are k places of zero charge, two for N and three for P. One is vacant and the rest carry uppers. Specify one common coherent choice or mixture of vacancy ranks across layouts. The last rank gives the original sharp release. Other choices are **new preparations**. This family excludes correlations of the rank choice with the original amplitudes.

Every holder counts four continuing records per sweep, including waits, on the recorded matching sequence. On each copy choose a terminal measurement. Never read through the flight. For each delayed window sample a sweep uniformly. Sum the pre-visit squared cuts in thirds divided by 108 and the active odd exchange probabilities times π/2 over its four counts. This gives D in radians per sweep. The companion contributes 0 on N and 1/3 on P. Use separate copies for incompatible tests. Keep every attempt.

For the early measurement the end holder simply records C, L or zero charge. No colour or vacancy analysis is needed. Let F be the signed incoming cut in thirds at count 20. Its mean is three times the L frequency minus the C frequency.

## How to reverse the order

Keep N sharp. Write a and b for the first and last neutral ranks on P. Each row is a new P launch. Entries with equal populations give identical position, charge and colour reports at launch. No disjoint layer of nearest-neighbour exchange tests can connect a to b. The vacancy can change neutral rank by at most one in a matching. Thus even the joint exchange signs in one matching cannot distinguish the two phases. This statement covers that apparatus. A supplied control on separate copies first asks whether the last three positions all have zero charge, preserving the alternatives for the vacancy. Fully exchange 7 with 8 and test the sign at 8 with 9. The control distinguishes the first two rows perfectly on .001634 of attempts. Count all other layouts as misses.

| P preparation | Mean F | D(N) − D(P), sweeps 6–300 | Sweeps 301–600 |
|---|---:|---:|---:|
| (a + b)/√2 | −.429338 | +.063203 | +.058786 |
| (a − b)/√2 | −.417419 | −.047645 | −.229076 |
| (a + i√3 b)/2 | −.433524 | +.082574 | +.002655 |
| (a − i√3 b)/2 | −.430269 | +.081429 | −.009841 |
| b alone | −.440414 | +.156224 | +.077959 |

Here i denotes the imaginary unit. The first two launches have probabilities 2/3 and 0 of the [uniform rank outcome](other_end.md#what-if-the-far-end-is-vacant). The next two both give 1/3. They agree even on that conserved record. Their later difference depends on the imaginary part of the response between a and b. The first sign contrast and the mean charge signs below were selected in the first window and checked in the second. The equal-symmetry comparison and detector choices were made after inspecting both windows.

## Why two early readings suffice

For every charge layout resolve the incoming amplitudes by vacancy rank. Write V for this isometry from the k launch choices. At any stop with evolution U and terminal question B, compress the question to \(V^\dagger U^\dagger B U V\). Its expectation on the launch gives the observed mean. This includes mixtures by linearity.

Each swap either preserves neutral order or permutes two neutral ranks. Hence the uniform rank projector commutes with every exchange including its writes, every electric reading and their propagators. V intertwines that projector with the uniform projection on the launch choices. The compressed charge and D questions therefore split into a scalar and a Hermitian block of size k−1. Including the identity this space has real dimension \(1+(k-1)^2\).

* On N, identity and F span both dimensions.
* On P, identity and the C and L frequencies at each of 16 and 20 span all five dimensions. Thus **every future D** on this prepared family is determined by these records and the specified evolution. The numerical rank test uses real and imaginary entries together. Its smallest singular value exceeds .00079. Each of these stops alone misses both delayed responses. For a missing component R orthogonal to identity and the measured questions, the two mixtures \(I/3\pm R/(3\|R\|_F)\) give identical frequencies there and differ by over .03 in D.

The [Lean checks](ReleasedOrder.lean) prove the two-variable inversion, a missing direction under one scalar comparison and the disk bound with measurement error. The numerical rank and operator calculations are separate. The receipt gives the affine coefficients for each window. Divide the stored integers by `unit` for rates, means, extrema, coefficients and bounds. Apply each coefficient row to (1,F) for N or (1,C₁₆,L₁₆,C₂₀,L₂₀) for P. The operator identities determine the coefficients without fitting a mass, a phase or a list of launched examples. The two windows use different coefficients.

With known populations on a and b and no middle component, the single C and L distribution at write 20 fixes both D means. The real and imaginary parts of the two a,b matrix entries form a two-by-two matrix with smallest singular value above .00195. Its inverse gives absolute coefficient sums below 34.3 and 90 respectively. Taking only the signed mean loses one component.

**Shorter sign test.** With N sharp and equal populations on a and b, even an unknown mixture satisfies

    −4.2447 < D(N) − D(P) + 10 F < −4.2073     sweeps 6–300
    −10.2842 < D(N) − D(P) + 24 F < −10.2083   sweeps 301–600.

Indeed the mean of a two-by-two response is half its trace plus an unknown term bounded by the magnitude of its off-diagonal entry. Apply this to D(N)I − D(P) + βF restricted to the two ranks. At the first two reported F values an uncertainty of ±.0005 in F still resolves both signs with margin over .007. This shortcut does not apply to the last three rows.

## What the other holders see

On terminal copies, locate the fifth occupied position. Read the central charge and sum both charges at distances two and four, counting a vacancy as zero. Also ask the [ordered triple question](../row_13/mobile_nine.md) on separate copies. The following are outward bounds on **window means**, uniform in the common rank input, obtained from the extremal eigenvalues. Each of the four pre-visit offsets receives equal weight. These measurements need occupancy records in addition to the single end detector. For example, the two sharp N ranks give the same charge and duration means at every stop by neutral interchange, yet only the last rank puts the original vacancy at seat 9.

| Preparation | Centre, e | Two links, e | Four links, e | All three tags |
|---|---:|---:|---:|---:|
| N, either window | >.005 | <−.153 | >.13 | >.306 |
| P, either window | >.072 | >.092 | >.28 | >.194 |

The signs survive both orderings. Individual stops can differ. The second positive region rules out a centre surrounded solely by negative charge in this profile. These are link distances on a path. Tag successes do not identify the same three constituents along one history.

## Resolution and scope

The total squared cuts including the held cut are at most 172 on N and 208 on P per count. With nine active exchanges per sweep the D norms are below 22. The [held-line error allowance](nine_meter.md#numerical-scope) of \(2\times10^{-7}\sqrt{2}/.995\) in vector norm is unchanged by the rank lift or unitary propagation. This changes any rate by under .0000003 and a difference of direct D means by under .000013. Allow .0001 further error on a difference for numerical replay. The regression checks compare the operator residuals and recompute the receipt. These are numerical allowances, without a formal floating-point enclosure.

For the two-stop test the sums of absolute nonconstant coefficients are below 16.1 on N and 291 on P. If errors including preparation in F and each P rate are at most .000005, the propagated error in the gap is below .00154 before replay error. These are required detector precisions. No finite-shot data were collected.

A constant price per conserved stock cancels across these complete inventories. Nevertheless the two equal-symmetry examples require different corrections even after accounting for every initial one-layer price. The duration difference varies with launch and delay. We still need a preparation of isolated bodies with a calibrated rest comparison and independently measured [companion and binding contributions](rest_binding.md). No particle identity or conversion to eV follows here.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_15
.venv/bin/python -B -W error -m "$p.released_order"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_released_order"
~~~
