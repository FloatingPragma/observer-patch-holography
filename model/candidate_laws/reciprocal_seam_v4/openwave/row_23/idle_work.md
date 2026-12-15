# A closed electric pulse changes the next switch bill

**Holder 2967 can predict a price change from five charge frequencies.** The electric intervention itself pays zero net electric price. On two launches the same held pulse increases the price of switching contacts by .06777 radians on one and lowers it by .34265 on the other. Both readings give the same electric coefficient. No nonconstant energy of the guide can be unchanged on every trial type if both a free sweep and this pulse are counted as free.

[Rates](idle_work.json) · [Replay](idle_work.py) · [Independent checks](test_idle_work.py) · [Earlier supplier](action_bank.md) · [Contact law](../../SPEC.md#the-local-comparison)

## 2a · Three continuing records

Use the [two-lower guide](pair_kick.md) at zero bias, release `20261203-electric-seams-v1`, Level 4, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Supply sharp placements and matching writes with the same compensated exterior. Count visits A, B, A including waits. These are simulated follow-ups. The integer circulation, timing and fresh comparisons use the [closed-loop apparatus](charged_edge.md).

At the first visit's end, while changing to B, put 9j electric units around 2967 → 2964 → 3048 → 3051 → 3049 → 2966 → 2967. Keep this setting through B and undo it **before** switching back to A. The first link waits during B and the return avoids the guide. No other exchange or face operates on the return. All added exterior prices are common to the alternatives. The circuit is supplied between visits.

At count three ask only whether 2967 holds a lower. Record the fraction Pⱼ over all attempts. Train on j = −1, 0, 1, 2. Use an independent count-one frequency t of the lower leaving 2967 on the first launch. Hold out three further doses. On fresh copies test the prediction by 2967 and 2964 reading the odd exchange sign including its write at count two. Call the odd frequency Oⱼ.

| Initial lowers | P₋₁ | P₀ | P₁ | P₂ | Held P₃ | Predicted switch change at 3 | From odd signs |
|---|---:|---:|---:|---:|---:|---:|---:|
| 2967, 2989 | .058871 | .173394 | .337333 | .510549 | .650634 | +.067768 | +.067768 |
| 2967, 2996 | .259392 | .251742 | .304911 | .405882 | .529934 | −.342645 | −.342645 |
| 2967, 2964 | .750302 | .750302 | .750302 | .750302 | .750302 | unresolved | 0 |

Here 3 in P₃ and in the price columns indexes the dose. The second charge can share the leading pair in the near trial. In the last trial both ends initially carry lowers, so no phase comparison is left on B. Adding an extra circulation of 27 units only on the first held j=3 trial type gives .616022 instead of .650634. A dose error can imitate a changed coupling.

## Which cost is recovered?

Let N be occupancy of the first site and χ the coefficient of a squared electric reading. The first cut is 3−3N. Expanding its square shows that the pulse adds a scalar minus jθN on B with θ=54χ. Since B commutes with N, opening and closure exactly cancel in the mean active price. The net output relative to unpulsed B is exp(ijθN) up to phase. Neither the electric squares nor any active B sign has changed. At the switch to A only the first exchange S can change its mean. Thus the difference in switch cost is 2g(Oⱼ−O₀) in angular units, or six times that in the registered work units.

Write Z for the sum of left-lower amplitudes times conjugate right-lower amplitudes in the one-lower part of this pair just after unpulsed B, pairing identical spectator words. On this pair the next A has generator with diagonal (−d,d) and off-diagonal −g up to a scalar, d=9χ/2. All other operations on this layer cancel in the local marginal. For w²=g²+d² and the supplied short branches 0<θ<π, 0<g<1.5, the contact gives

    t = (g sin w/w)²,    T = dt/g − i√(t(1−t)−(dt/g)²),
    Pⱼ − P₀ = 2 Re[(exp(ijθ)−1)Y],     Y = TZ,
    2g(Oⱼ−O₀) = −2g Re[(exp(ijθ)−1)Z].

T is the stay amplitude times the conjugate transfer amplitude. The first two contacts leave every diagonal charge frequency independent of the pulse. The third is the earliest possible response in this experiment. Use

    cos θ = ((P₂−P₋₁)/(P₁−P₀)−1)/2,
    Re Y = (2P₀−P₁−P₋₁)/(4(1−cos θ)),    Im Y = (P₋₁−P₁)/(4 sin θ).

This gives χ=.0092592593 in both resolved rows. A common offset and gain on the four P's cancel from the angle. To infer price use absolutely calibrated probabilities. With t=.4996980763 the unique g is .78539816, since g/w and sin w increase here. Neither value enters the inversion as data. The quadratic electric rule, charge writes and the use of a common coefficient during waits and exchanges are hypotheses. The [wider branch comparison](turn_scale.md) used a different preparation.

For errors up to 10⁻⁶ per probability around the receipt, the denominators P₁−P₀ exceed .053. The cosine costs less than .00008 and the angle .00017. By monotonicity in g and decrease of sin(w)/w in w, .784<g<.787. Substitution with |Z|≤1/2 and |Y|≤1/4 bounds errors in T, Y and Z by .00009, .00021 and .00052 respectively. Through |j|≤3 the phase factor costs .00051. These give errors below .0012 on the held hit predictions and .006 on the predicted price change. These are required resolutions.

## 1 · Why omitting all other work cannot succeed

At each sweep independently choose zero or one positive dose with equal probability. Forget the coins. **The mean of every terminal observable converges to its uniform mean over all 66 placements**, whatever the initial preparation. This uses only the pulse on the waiting end. No dephasing operation or monitor in flight is needed.

Let F=BA, V=exp(iθN). An eigenoperator X of the averaged conjugations by F and VF with eigenvalue of modulus one must be an eigenoperator of both with that same eigenvalue. This follows from equality in the Hilbert–Schmidt triangle inequality. Hence X commutes with N. Suppose it commutes with occupancies n₀,…,nₖ. Form their sum L. For k even conjugate L to F†LF, for k odd to FLF†. X commutes with that result too. The layer without the crossing cancels. In the change from L, discard the blocks between different nₖ. This algebraic compression still commutes with X and gives exactly

    t (nₖ₊₁ − nₖ).

Indeed equal pairs stay put. Every unequal pair flips with the same t since the first lower sees fields 0,3 and the second sees −3,0. Induction makes X diagonal. Every diagonal stay and every single neighbouring move in F has nonzero amplitude. The endpoints of such a path fix the net transfer through each bond, which is served just once. Thus each has a unique sequence of intermediate placements. The stays force eigenvalue one and connected moves force X constant. A contraction has no growing Jordan blocks on the unit circle. This proves the limit.

Even if only sharp starts and subsequent pulse histories are admitted, an unchanged mean on every such history therefore assigns the same price to every sharp start. With arbitrary coherent preparations the only invariant Hermitian reading is scalar. The unpulsed guide alone allows nonconstant conserved readings. The intervention can draw work from switching or from supplied apparatus despite its vanishing direct electric bill. No price of operating that apparatus has been measured independently. The comparison leaves the energy per identical lower at fixed inventory, absolute rest standards, a charged production threshold and any intrinsic change with physical momentum open.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_23
.venv/bin/python -B -W error -m "$m.idle_work"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_idle_work"
~~~
