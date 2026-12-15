# Can a single electric contact predict the wave gap?

**One sharp transfer and one exchange sign predict the zero-pitch half splitting.** Reversing the electric gradient flips the signed comparison and leaves the wave gap unchanged. With fixed exchange angle the same calculation removes one of the two independent local gradients in the [angular survey](../row_26/turn_medium.md).

[Rates and controls](guide_price.json) · [Calculation](guide_price.py) · [Independent checks](test_guide_price.py)

## 2a · Compare two different preparations

Use the [ten-holder guide](../row_30/README.md#the-comparison) from 1207 to 1237 on Level 4, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are simulated follow-ups. Keep the fixed colour holds, matching electric writes and one balanced exterior per field setting f. Each sweep takes two local continuing records.

Release a lower at 1239. After **one** count read its transfer probability p to 1238. On separate copies measure the probability u of an odd exchange on that same pair including its link record. Independently use all five cells with zero envelope pitch. At count two sum the three central return probabilities on the Z,X,Y inputs. The [short branch](../row_30/README.md#from-the-ordered-visits-to-the-band-bound) gives c = cos δ from the positive square root of (5 times the sum minus one)/2.

The first active pair has generator diag(0,D)+g(I−swap) up to a constant. Conservation of its mean gives z = 1−2u = pD/g. The alternating pairs have opposite detunings. Multiplying their rotations gives p = (g sin w/w)² and 1−c = pD²/(2g²), where w²=g²+D²/4. Thus

    2p(1−c) = (1−2u)²,        sin²w = p+(1−c)/2.

The first identity predicts the central reading without inputting either coefficient. To infer their scale, take 0<w<π/2, g=w√p/sin w and D=gz/p. The lower changes the squared cut by 6f+9 on the first link in the cell, giving χ=D/(6f+9).

| f | p | u | Predicted and measured c | D per count |
|---:|---:|---:|---:|---:|
| −1 | .49996645 | .49115865 | .99968730 | 1/36 |
| 0 | .49969808 | .47349019 | .99718722 | 1/12 |
| −2 | .49996645 | .50884135 | .99968730 | −1/36 |

All three return g≈.78539816 from the charged contact alone, agreeing with the independently launched neutral. They give χ≈.00925926 radians per squared field unit per count, agreeing with the [four-holder star](star_lines.md) on its own clock and normalization. The reversed field control shows why the unsigned wave data alone do not give the sign of D. Absolute probability errors of 10⁻⁹ on p,u cost below 3 × 10⁻¹⁰ on predicted c and 4 × 10⁻⁹ on D at these settings. The inverse for g increases with p and |z|, and |D|=|z|w/(√p sin w) decreases with p here. The tests check the endpoint values. Allow another 4 × 10⁻⁹ on the direct c from the three returns. These are required precisions, without a sampling claim.

## 2b · Which gradients can be eliminated?

Suppose the same alternating family describes each local probe on a smooth band in the [turning calculation](../row_26/turn_medium.md). Write x=1−cos k, j=k sin k. The paired bearing slope takes the form

    L = −A + αB + (C+xP)/j,
    C=−r√F c′/p,    P=r√F p′/p,

with primes along areal radius. The calibration is local. It does not identify native cells and sweeps with common proper units.

**Fixed exchange angle.** Differentiate p and c=cos(2w)+2p along w at fixed g. With h=p(w cot w−1),

    b = dp/dc = h/(2h−w sin(2w)),      P=−b C.

This gives b=.10730961 and .10737922 on f=−1 and 0. No radial detuning profile is needed. Invert the columns −1, α, (1−bx)/j on pitches .2, 1 and 2.4. The largest absolute row sum of the inverse is below 4.14 at the nominal calibrations. The fourth pitch 3 is now a check. A synthetic unit change in P with C held fixed misses the fourth prediction by over .53 on either setting. Such a change is locally possible if g can also vary, as the two-parameter Jacobian has full rank.

**If g may vary**, a separately measured signed gradient T=r√F u′ would suffice instead. Differentiating the parameter-free identity gives

    C+xP = [x−(1−c)/p]P − 2zT/p².

Subtract the known term. The remaining three-column inverse has maximum row sum below 44 on the same pitches. At k=2 asin(|D|/(2g)) the P term vanishes exactly. With both fixed g and T measured, C=−2zT/[p(p−b(1−c))], so only A and B remain.

The native exchange angle is fixed by the rule. In fact identical discrete settings on identical registered guides also hold D fixed. The derivative comparisons describe possible effective media. The two f preparations are not neighbouring radial samples, and no T or bearing was observed. Transferring this description to a common geometry still requires the local mode and clock calibration. The shared electric coefficient tests a consistency relation. It leaves the intrinsic change of coupling with momentum and its lightest charged onset open.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_23
.venv/bin/python -B -W error -m "$m.guide_price"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_guide_price"
~~~
