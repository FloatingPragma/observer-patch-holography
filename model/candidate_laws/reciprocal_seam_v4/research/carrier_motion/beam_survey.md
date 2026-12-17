# Can the three class echoes measure the boundary of GHI?

**The source predicts a new local pulse response. Counting the full set of modes reached by these probes gives zero change at every filter width.** Counting just the three measured returns gives a change, but they fail the test for a complete scalar survey. The result separates two measurements that agree at zero delay.

[Recorded rates](beam_survey_rates.json) · [Inversion](beam_survey.py) · [Results](beam_survey.json) · [Exact checks](test_beam_survey.py) · [Finite implications](BeamSurvey.lean) · [Exterior comparison](beam_field.md#eight-contacts-and-the-entropy-comparison)

## 2a · An active test on the same local input

Use [the enrolled GHI contacts](ruler_source.json) on Level 202 radius 3000, release **20261203-electric-seams-v1**, seed 2026120202, manifest SHA-256 **4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47**. G, H and I are 1549354373, 1549354375 and 1549354418. The archive supplies the contacts. The new records are computed follow-up probabilities. Use the identical local inputs and hidden choices of the [vacancy trial](beam_parity.json). On separate copies release GHI alone, three equal charges, both initial fields zero and fixed exterior. The native priorities 9 and 11 give GI then GH. Each cycle is two local continuing writes including waits, counted from the agreed launch before GI. There is no conversion to proper seconds. This is a fresh local test. The vacancy apparatus at V and the pilot at G do not operate on one copy.

On the [reference split](../../openwave/row_26/blank_capacity.md) prepare the two groups from GH and GI parity answers. Use selection probabilities \(3/5,1,4/5,0\) on \(00,01,10,11\) and retain all trials. GHI receive no labels. The [matched local direction](../../openwave/row_26/matched_sources.md) has the following representation, with \(z\) the change in switch probability and \(X,Y\) the GH and GI swaps.
\[
 R(z)=I/27+z[-4I+6(X+Y+XYX)-9(XY+YX)]/60.
\]
The selected and remaining groups correspond to \(z=1/18,-1/9\). One- and two-holder readings agree initially. The transfer of this preparation and independence from any outside history are supplied. The selected group need not arise as an unprobed global preparation.

**Two instruments.** Take \(P\) to be the rank-one colour projector at booked port 0. A common change of basis identifies its ray with the one-dimensional class of the [entropy comparison](../../openwave/row_26/class_screen.md). Use the same class frame on every copy. At sender \(j\) and receiver \(i\) use the following alternatives.

* First ask the binary class question at \(j\). After \(n\) cycles ask it at \(i\). The first measurement preserves coherence inside the other class. Report the match frequency \(m\), with no intermediate observation. For the sign \(B=I-2P\), the product mean is \(2m-1\). The unprobed mean and variance are \(1/3\) and \(8/9\). Normalize to \(C_{ij}(n)=(9m-5)/4\). In particular \(C(0)=I\). Using the mean **after** a disturbing first reading would change this calibration.
* Replace the first question by a booked pulse \(\exp(i\theta P)\). After the same delay ask just the final question. The reference is a separate launch with the pulse off.

At G after one cycle,
\[
 C_{GG}(1)=\tfrac14+\tfrac9{16}z,\qquad
 p_G(\theta)=\tfrac13-\tfrac3{10}z\sin^2(\theta/2).
\]
For example, \(p_G(\pi)\) is \(19/60\) in the selected group and \(11/30\) in the remaining group. Their difference is \(-1/20\). The passive normalized difference is \(+3/32\). Either quarter pulse gives \(-1/40\) for the active difference. A rank-one phase supplies only a constant and first sine and cosine harmonics in \(\theta\). Equality of the two quarter answers kills the sine. The response is quadratic at zero pulse. A linear retarded response is therefore absent in this comparison.

**Independent prediction.** On the [external trials](beam_parity_score.json) A and C infer the change in H vacancy probability at eight. Divide by that receiver's switch slope calibrated on the two reference groups and multiply by \(-3/10\). The local probabilities in the last column use the booked pulse on separate held copies.

| Variation, high minus low | From A | From C | At G with a half turn |
| --- | ---: | ---: | ---: |
| Both | −.000601850 | −.000601739 | −.000601806 |
| Opposite | −.000277929 | −.000277695 | −.000277718 |
| GHI only | −.000380043 | −.000379856 | −.000380052 |
| BFA only | −.000000237 | −.000000001 | 0 |

At absolute error \(e=6\,10^{-7}\) per remote frequency, the numerator error is at most \(2e\) and the error in the slope \(b\) is at most \(12e\). For a true switch change \(|\delta z|\le .00201\) and \(b>.1249\) the propagated error is at most \(0.3(2+12|\delta z|)e/(b-12e)<3.0\,10^{-6}\). This bound assumes the same preparation, filters and exterior as the remote experiment. The local calculation uses probabilities rounded to thirteen decimals. It does not claim that precision in finite samples.

## 2b · What a complete wave survey would require

The [proper return proposal](../../openwave/row_26/proper_trace.md) needs normalized scalar overlaps with a matched wall, clock conversion and coverage. Test the simplest reading of the three class echoes as those overlaps. On the blank \(C_{GH}(1)=1/2\) while \(C_{HG}(1)=1/4\). Even granting the symmetric average \(S_n=(C(n)+C(n)^T)/2\), the blank gives
\[
 \operatorname{tr}\big[(I+S_2)/2-S_1^2\big]=5/8 .
\]
A complete three-dimensional cosine matrix would give zero by the double-angle identity. A projection onto three probes in a larger space need not. This comparison counts probe directions, not dimensions of space.

### Recovering the missing modes

For a positive matrix cosine representation write \(S_n=\sum_x T_n(x)W_x\), where \(T_n(\cos\theta)=\cos(n\theta)\). Use principal phases between zero and \(\pi\) radians per cycle when reporting frequencies. The following support argument itself uses only sampled cosines.

1. Convert the first seven trace readings \(n=0,\ldots,6\) to powers of \(x\). Find the monic cubic orthogonal to \(1,x,x^2\) with weight \((1-x)\operatorname{tr}W_x\). This gives \(q(x)=(x-1/8)(x^2-7/16)\).
2. The next reading gives zero for the integral of \((1-x)q(x)^2\). Positivity on \([-1,1]\) forces all visible frequencies onto the four roots of \((1-x)q(x)\). Use the first four matrix readings to solve for the four weights. The spare lags eight and nine agree within \(10^{-10}\) on all three inputs.
3. The [integer checks](test_beam_survey.py) rotate to the class basis, use real and imaginary blocks and verify the contact formulas and the first four moments exactly. With \(U=(I+iX)(I+iY)/(1+i)^2\), the map \(\mathcal C(A)=(U^\dagger A U+UAU^\dagger)/2\) annihilates each local sign under the polynomial \((1-x)q(x)\). The identity fixes every later symmetric reading by the cosine recurrence.

The weights are diagonal in the normalized directions proportional to \((1,1,1),(2,-1,-1),(0,1,-1)\) in G,H,I order. Set \(a=1+9z/4,\ h=1-9z/8,\ r=\sqrt7\).

| Cosine | Uniform | Second direction | Third direction |
| --- | ---: | ---: | ---: |
| \(1\) | 1 | \(4a/21\) | 0 |
| \(+r/4\) | 0 | \(h(1-2/r)/3\) | \(h(1+2/r)/3\) |
| \(1/8\) | 0 | \(a/7\) | \(a/3\) |
| \(-r/4\) | 0 | \(h(1+2/r)/3\) | \(h(1-2/r)/3\) |

Each weight has rank two throughout the reference split. A cosine model must therefore use at least eight modes. This minimum is attained. Factor each weight as \(L_x^T L_x\) with two rows, stack the factors to isometrically embed the three probes, then evolve the two rows of each block at its own frequency. This proves a minimal representation of the symmetric readings. It assigns no physical locations to the extra modes.

**A finite resolution check.** For an unaliased scalar Laplacian on a connected region, a Neumann boundary allows just one constant mode. A nonempty Dirichlet wall allows none. Our weight at cosine one has rank two. For uncertain readings put \(p=q/q(1)\). The filters \(p^2,(1-x)p^2\) have absolute Chebyshev coefficient sums \(81/49,162/49\). On the first two directions the exact filtered weights are at least \(1/7\) for the first filter and zero for the second. If only one independent mode has \(x>.99\), take the direction in that plane orthogonal to its projection. The second filter there must give at least one hundredth of the first. This requires operator norm error at least \(7/16281\) in one of lags zero through seven. [Lean](BeamSurvey.lean) checks the bound. For finite errors this forces two slow directions, without requiring two exact zero frequencies. Higher frequencies folded into the same cosine and spatially varying proper clocks remain alternatives.

### Why the trace cannot carry this local area change

For any fixed survey affine in an interval of source preparations at **all** lags, assume a positive finite cosine representation in a common time unit. Compare two endpoints with any strict mixture. Interpolate polynomials on the union of their three finite supports. The cosine moments fix the weight at each frequency, so it has the same mixture coefficients. Positivity makes its kernel the intersection of the endpoint kernels. Bracket any two interior points by the same endpoints. All visible frequencies and their minimal multiplicities stay fixed. Invertible recalibration of the probe basis preserves ranks. This argument concerns the unnormalized affine moments before any such recalibration. The table above directly checks the endpoints too.

For illustration apply the [one-wall filters](../../openwave/row_26/proper_trace.md) in cycle units. Put \(I(s)=(4\pi s)^{3/2}\sum_x m_x\exp[-s\arccos^2 x]\). Use \(s=1/16\). The volume estimate is \(2I(s)-I(4s)\) and the Dirichlet area estimate is \(2[I(s)-I(4s)]/\sqrt{\pi s}\).

| Weights \(m_x\) | Selected minus remaining volume estimate | Selected minus remaining area estimate |
| --- | ---: | ---: |
| Sum over three returns, \(\operatorname{tr} W_x\) | −.193185 | −.930559 |
| Complete minimal mode count, \(\operatorname{rank}W_x\) | 0 | 0 |

These are instrument diagnostics. The first line fails the coverage test and does not hold volume fixed. The second line stays zero at **every** width. If complete traces agree at every refinement, their limits and any volume and area coefficients of those limits agree. The target for an independently calibrated local area at fixed volume is \(\eta(A_+-A_-)=\ln(3)/20\), which is positive. This fixed-clock complete trace cannot give it.

The test leaves open independently calibrated cell-dependent proper clocks, an identification of the physical boundary, additional inaccessible modes and a jointly measured exterior. Affineness can also fail if continued interaction or correlations outside GHI change under the drive. The [remote volume criterion](../../openwave/row_26/remote_volume.md) explains why an independent volume variation then matters. Measuring that separate premise would distinguish a physical region from a change in how the class probes couple to fixed frequencies.

### Replay

~~~sh
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
python -B ../large-defect-collider/science/paired_space/beam_survey_rates.py --rer . --verify
python -B -m model.candidate_laws.reciprocal_seam_v4.research.carrier_motion.beam_survey | cmp - "$k/beam_survey.json"
python -B -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$k/test_beam_survey.py"
(cd Lean && lake env lean -DwarningAsError=true "../$k/BeamSurvey.lean")
~~~
