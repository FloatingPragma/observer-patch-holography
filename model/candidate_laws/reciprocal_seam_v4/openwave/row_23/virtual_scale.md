# A frequency-dependent exchange through one travelling charge

**With one fixed detector, changing the incoming pulse train raises the probability of exchanged colours from .636019 to .885809.** Reversing the electric bias reverses this preference even though all sharp launches give identical sharp histories. Three early rates, including a coherent comparison at count three, predict the response. Resolving the intervening motion explains the change with one constant encounter phase.

[Reports](virtual_scale.json) · [Native calculation](virtual_scale.py) · [Forecasts and controls](test_virtual_scale.py) · [Earlier many-port comparison](order_ports.md) · [Action with delayed returns](../row_13/memory.md)

## 2a · Calibrate without extracting anything

On Level 1 of release `20261203-electric-seams-v1`, seed 2026120113, use 7–5–2 with priorities 1,10. Manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. These are calculated follow-ups. Place colour 1, a lower and colour 2 in that order. Hold one compensating colour at 21, park other contacts and faces and keep all electric writes. With bias b = −1,0,1 the rightward cuts start at 2+b and −2−b. The receipt gives the complete nonzero exterior, verified on all six orders. Each holder counts continuing records including waits. Alternate 7–5 and 5–2 beginning on the left.

On fresh launches measure p, the probability that 5 still reports the lower at count one. At count three, if 5 has the lower, ask 7 and 2 for the even or odd sign of their two orders including writes. Use **unconditional** frequencies E and O. The joint sign analyser is supplied. The first and last bias give p=.500238569 on both. The sign pairs are (.042228256,.086625520) and the reverse.

Here is the reduction using the [local law](../../SPEC.md#the-local-comparison). Omit the scalar electric price at the initial order. At either end the lower costs an additional δ=−8b/108 per count. On the middle and active end the turn is the exponential of −i times

    [  g       −g  ]       with g=π/4.
    [ −g      g+δ  ]

Denote its diagonal by a,d and its common off-diagonal by h. On the other end the lower waits while the two colours meet. Their two signs acquire σ=1,−i respectively, times exp(−iδ). Resolve each sign separately. Use the immediate return as phase reference per count, dividing by a/|a|. Write

    r=√p=|a|=|d|,   T=1−p,   x=exp(−iδ) (d/r) (r/a)².

The first return to the middle has amplitude r at count one. After leaving on the first count the lower must wait, then either return or stay away for another two counts. The two crossings give h²=−T d/conjugate(a) by unitarity. Hence the first-return amplitudes at odd counts 2j+1 for j≥1 are

    fσ(2j+1) = −T σx (r σx)^(j−1).

All even first returns vanish. The same formula holds starting on the other side. Without sorting, the count-three amplitude for each sign is r³−Tσx. Thus

    (Re x, Im x) = [(p³+T²)(1,1) − 2(E,O)] / (2Tr³).

No frequency scan enters this inversion. The receipt also includes a separate count-one odd comparison u on the active link. Its signed price δ=g(1−2u)/T predicts x using the two-level turn, with no use of E or O. The phases of x are .606905, .785398 and .963891 radians in bias order. Removing the electric differences gives the middle value.

**Check without a delay detector.** For each sign start F(0)=1 and add all first returns, F(n)=Σⱼ fσ(j)F(n−j) for 1≤j≤n with fσ(1)=r. Half the difference of the two F(17) gives the amplitude for the reversed colours and a lower back at 5. The predicted probabilities .09538118, .10803986 and .09538118 agree with fresh uninterrupted releases within 10⁻⁹.

**Why sharp records miss the sign.** Subtract the common initial electric price and gI. In the six distinct orders each exchange reverses permutation parity J. The diagonal changes sign on reversing b. Thus each centred generator obeys H(−b)=−J H(b) J. The turns and any ordered product are related by complex conjugation and J on both sides. Every sharp launch and sharp final word have identical probabilities under reversal. Intermediate sharp word projections commute with J, extending the statement to their joint histories. Coherent parity tests evade it.

## 2a · Two outer colours as one effective contact

On separate trials coherently store both orders whenever the lower first returns. Continue the remaining amplitude. Supply phase-preserving routing and storage until count 159. For L=80 odd stops combine slot j=0,…,79 with weight exp(2ijω)/√L in the immediate-return frame. Count each order at this port per original launch. The clock and analyser set ω in radians per continuing count. The phase reference requires a matched bypass, for example interferometry of the immediate amplitude against it before the scan. A shift of the reference shifts the frequency axis.

Summing the geometric series for each parity gives

    yσ = σx exp(2iω),       Uσ = (r−yσ)/(1−r yσ).
    P = |U₊−U₋|²/4 = 1/(1+K²),
    K = [2r (cos θ + sin θ) − 1 − p]/T,    θ=arg x+2ω.

Both U have unit modulus. Thus the reduced exchange strength P between separated orders equals L times the reversed-order port frequency up to the tail. The other port multiplied by L gives 1−P. This is a normalized response. The raw probabilities in the receipt include misses.

| Bias | −π/8 | 0 | π/8 | π/4 |
|---|---:|---:|---:|---:|
| −1 | .659235 | .532300 | .924334 | .160009 |
| 0 | .971405 | .500000 | .971405 | .100000 |
| 1 | .924334 | .532300 | .659235 | .067643 |

The predictions agree with all measured entries within 10⁻⁹. Leaving a distinguishable delay mark changes the scaled reversed rate to .299847 at either nonzero bias, independent of ω. The equal-square control b=0 retains the same inventories, exchange and geometry. The reversal of the frequency asymmetry requires the electric difference in this comparison class. A one-body price on the lower reproducing δ would give the same readings.

**Remove the return phase.** On separate copies take both signs at the frequency port. For each amplitude v compare with a matched bypass at relative phases 1,−1,−i,i. The receipt stores |1+phase·v|²/4 in that order. The first minus second and third minus fourth recover the two quadratures. Multiply by √(2L) to get Uσ. Form (r−Uσ)/(1−r Uσ) for each sign. Their odd-to-even ratio is **−i** on every setting within 3×10⁻¹⁰. The common phase of the round trip cancels in this ratio. The two interferometer bypasses still require accurate phase alignment. The delayed response gives a measurable interaction between the separated colours. It supplies no independent change of the electric coefficient, nor an onset from the lightest charged excitation.

## 2a · Move the scale to the input and fix the detector

Supply a coherent choice of launch time in L=80 slots with amplitudes

    αⱼ = exp(−2ijω)/√L,     j=0,…,79.

**Calibrate before entry.** On separate input copies pair successive slots starting randomly at 0 or 1, including the pair 79,0 in the second matching. This closes only the controller labels. At each pair take the bright output (left + q·right)/√2 for q=1,−i. Double each total bright probability and subtract one. The two results are the real and imaginary parts of the cyclic adjacent overlap, exp(−2iω) on the chosen settings. This measures the incoming temporal pitch modulo π per count, independently of the return, with a common phase reference.

**One unitary circuit.** Use six live words and two stored orders per slot. The incoming amplitude in each slot starts in order 1,5,2. These are alternatives of one launch. All storage waits have their electric phases compensated on the supplied reference. At count 2j swap slot j with the two live middle-lower coordinates. Take the left visit, swap back at 2j+1 and leave that slot untouched thereafter. If another slot remains take the right visit.

No occupied input is erased. The live middle coordinates are initially empty. After the first load only the left visit can move the lower from the middle to an end, which must be the left end. The swap back stores the middle orders, leaving only a possible left-end amplitude live. The right visit cannot move that lower. This proves the same statement at the next loading, including on a superposition. The calculation checks unitarity on all 166 columns. The single-impulse measurements above use the first incoming slot only. Coherent control of release, phase compensation and storage are supplied operations outside the free visits. A clock can record each scheduled stop, but no additional record may reveal which slot entered.

**Fixed terminal reading.** At count 159 keep the same sharp question on every trial. Count a reversal in any stored slot as a success. Both the unchanged order and a lower still live count as misses. For hₘ=[f₊(2m+1)−f₋(2m+1)]/2, the reversal amplitude at output j is Σₘ₌₀…ⱼ hₘ αⱼ₋ₘ. Hence the last-slot frequency agrees with the earlier single-impulse frequency port, and the full prediction is

    Pr(reversal) = (1/L) Σⱼ |Σₘ₌₀…ⱼ hₘ exp(2imω)|².

| Bias | −π/8 | 0 | π/8 | π/4 | Entry slot marked and ignored |
|---|---:|---:|---:|---:|---:|
| −1 | .636019 | .527162 | .885809 | .162056 | .292598 |
| 0 | .919275 | .496250 | .919275 | .102250 | .292750 |
| 1 | .885809 | .527162 | .636019 | .069654 | .292598 |

These are probabilities per launch. In the last column the input intensity and all operations are unchanged. An unread entry mark removes cross terms, giving Σₘ(1−m/L)|hₘ|² at every pitch. The nominal coherent predictions agree within 10⁻⁹. In the receipt `orders_and_late` lists unchanged, reversed and still live.

## Resolution

For r<.708 the omitted amplitude per sign is at most .708⁷⁹/(1−.708) < 10⁻¹¹. Allow error ε=10⁻⁶ in each calibration frequency p,E,O. On .499≤p≤.501 the denominator in the inversion exceeds .35 and its derivative is below .38 in magnitude. The numerator derivative in p has magnitude below .27. The error per quadrature is at most 8ε. Thus the rotated sum in K costs at most 16ε. Its multiplier is below 2.84, and the partial derivative of K in p is below 21 in magnitude. With the transfer slope in K bounded by one, the forecast error is below 67ε at calibrated ω. Absolute error ε on the terminal port adds 80ε. An angular error of 10⁻⁵ on ω including the reference adds less than .000081 to the ideal normalized curve. This resolves the reversal. The tighter numerical comparisons, including the inverse phase check, use the stored rates in trillionths. These are apparatus requirements, with no sampling claim.

**Input control.** For any controller preparation on the admitted incoming order, if both bright rates agree with target to 10⁻⁶, the mean of the real part of the target-aligned cyclic shift is at least 1−2√2 × 10⁻⁶. Its unique top mode is the target train. The next eigenvalue is cos(2π/L), by the discrete Fourier basis. Thus the trace distance to the target is bounded by √[2√2 × 10⁻⁶/(1−cos(2π/L))] < .031. This bounds the change of any terminal probability even for mixed inputs.

Normalize the recovered x to unit modulus, at a cost below 24ε in complex distance. In the finite train prediction, |Δr|≤ε and r≤.708. Summing the absolute coefficient errors from the geometric series gives at most ε[1/d+.501(1+24)/d²] for d=1−.708. Each partial amplitude sum has magnitude at most .501/d. The squared-rate error is below 530ε. At ε=10⁻⁶, even adding the .031 input allowance and .001 terminal error on each arm keeps the preference at opposite pitches resolved. These bounds assume calibrated reference and timing, a stable circuit, no additional input label and the stated two-order comparison. The temporal scale is a prepared probe frequency. The result gives no absolute rest energy or identification with a particle threshold.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_23
.venv/bin/python -B -W error -m "$m.virtual_scale"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_virtual_scale"
~~~
