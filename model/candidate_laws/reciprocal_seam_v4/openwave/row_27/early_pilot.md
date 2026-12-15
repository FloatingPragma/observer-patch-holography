# An electric pilot before the six contacts

**Reversing a prepared loop changes how strongly P and R respond to the GH colour correlation.** On the balanced setting the lower has identical location probabilities for either pilot sign through five material visits. At six the two paths to V interfere. The emitted signal then changes at both receivers in precisely the ratio predicted by the unchanged field transfer. No change of bearing or travel time is needed.

[Launch and transfer](early_pilot.py) · [Rates and signed loops](early_pilot.json) · [Independent checks](test_early_pilot.py) · [Unbiased release and later pilot](aperture_delay.md)

## Enrolled contacts and electrical closure

**1 · Substrate.** Use the [Level 202 fork](aperture_clock.md), release `20261203-electric-seams-v1`, run `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The archive gives the ports and priorities. The preparations and follow-ups below are supplied.

In thirds of charge, put +1 at D, G, H and −3 at V. The six paths in [the calculation](early_pilot.py) each carry one directed unit. Their sum has zero field on the three enrolled links and exactly the required divergence. The extra held +1 readings are at 1549354378, 1549354383 and 1549365832, with −3 at 1549354425. This also gives one explicit exterior for the zero-launch comparison.

Add integer multiples u and c of the signed boundaries U and C, respectively the 10-link face starting H→V and the six-link face starting V→H. Both sums are divergence free, with reciprocal writes at both ends. Then

    (E_DG, E_HG, E_HV) = (0,c,u−c).

The [registered release](../../SPEC.md#the-local-comparison) still uses only the tree DG, HG, HV with priorities 10, 11, 35, repeated twice. The rest of the field, including the return path of each loop, stays fixed throughout that trial. The loops specify distinct sharp **inputs**. They do not interleave a face turn with a live matter turn or coherently compare sectors with different exterior phases. An integer electric sign is an independently selected setting. The initial magnetic difference is zero.

## 2a · What changes first

Use the [GH preparation](../row_26/relay_entropy.md), uniform independent D, G and H given distinct names with probability w and the same name otherwise. By common rotation symmetry the code can fix G at 1 and H at 2 or 1. Take w=1/3, 2/3 and 1. The GH odd frequency after DG remains s=1/6+w/4. A pilot σ=±1 changes the sharp input before DG. Randomize independently with probabilities (1±λ)/2. The derivative in λ is exactly the half difference of the two means. This is a linear comparison of complete trial distributions. It is a finite difference in electric flux. Doubling a step need not double the response.

At six read the lower site V, H or G and hence the electric **changes** (HV, HG)=(0,0), (−4,0) or (−4,4). Keep every attempt. Hold the charges and start the [free field comparison](aperture_delay.md#hold-the-propagation-test-separate) from the terminal writes, matched against the frozen input with the **same** pilot and exterior. P 1549354416 reads port 8 at field write two, R 1549365868 reads port 10 at three. The direct response of the loop and common exterior cancels. This is a supplied handoff between two experiments. The pilot itself is extended in space, so its first arrival cannot be timed by this subtraction.

For each reported quantity take the λ derivative, then difference between two w arms and divide by their difference in w. The endpoints w=0,1 in the receipt interpolate all three trials exactly. The following values are the resulting slopes.

| (u,c) | H→V | P8 | R10 |
|---|---:|---:|---:|
| (σ,0) | −.02684138 | +.000165688 | −.000027615 |
| (σ,−2) balanced | −.03001046 | +.000185250 | −.000030875 |
| (0,−2+σ) | +.02878843 | −.000177706 | +.000029618 |
| (σ,−2+σ) | −.00126465 | +.000007806 | −.000001301 |
| (2σ,−2) | −.05825859 | +.000359621 | −.000059937 |

**Why the signs matter.** Subtract the initial price. The two electric increments for V→H and H→G are x=[16−8(u−c)]/108 and y=(16+8c)/108. Use the [two-site stay and exchange amplitudes](aperture_delay.md#why-the-sixth-visit-distinguishes-the-arms) a(x), t(x). The two paths returning the lower to V have coefficients

    A = a(x)²,     B = a(y)t(x)² exp(−2ix).
    p₊ = |A+B|²,    p₋ = |−iA+B|².

The common colour turns DG, HG, DG have GH odd weight f=3/8−w/16 as in the zero-launch calculation. Thus V occurs with probability (1−f)p₊+f p₋. G has probability |t(x)t(y)|² independent of w. At fixed pilot, the derivative of the HV mean with respect to w is (p₊−p₋)/4. Taking the half difference in the pilot sign predicts the first column without receiver data.

For the balanced pilot, x=−2σ/27 and y=0. Both signs give transfer probability .49976143 at three, then half of that at G at five. Reversing both detunings sends A to −A* and B to iB*, interchanging p₊ and p₋. With σ=+1 the two are .07241045 and .19245231. Their interchange produces the signal at six. Copy the lower location at three and discard the answer. The two paths no longer interfere and the entire mixed response vanishes. The checks use a nonselective measurement with both branches retained.

### Does the optical contrast measure net work?

The [electric price](../../SPEC.md#switching-contacts) ΣE²/108 changes by x(1−Pr[V])+y Pr[G] on average. The held exterior cancels. In the balanced experiment both x and the w slope of Pr[V] reverse with σ. The price slope is **−.000555749330 for either sign**, so its mixed λ,w response vanishes exactly while both optical responses survive.

This endpoint change would equal net work supplied by ideal switches starting and ending with the electric term alone, counting every change of contact. Each intervening fixed generator conserves its own mean. The experiment measures no work reservoir or costs of preparation, handoff and detection. Adding a constant per lower changes only the common phase throughout this fixed inventory. These records cannot determine its rest energy.

## 2b · A prediction for a separate receiver

The HG contrast is zero on all these arms. A unit HV electric change gives −1/162 at P and +1/972 at R with all preceding coefficients zero. Therefore P predicts R by multiplication by **−1/6**, including under reversal and the two-unit control. The later magnetic pilot still has the same gain on every terminal charge layout. These comparisons isolate a change of emission from local interference. They constrain no change of the propagation law. Unknown varying gains or a simultaneous live field and matter evolution require another comparison.

At a w difference of 1/3 the balanced R contrast before division by that difference exceeds .00001029 in magnitude. With calibrated gains and exact settings, errors below .000005 in each frozen-subtracted arm mean suffice to resolve its sign, since the two half differences cost at most twice that error. These are calculated means, without a sampling claim.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$m.early_pilot"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_early_pilot"
~~~
