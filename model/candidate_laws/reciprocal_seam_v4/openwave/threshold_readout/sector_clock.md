# Which charge transition can the eight electric probes see?

**All eight probes miss a change in the total charge of the first nine holders.** A pair at the boundary can see it with two exchange-sign readings. An extra phase at that pair changes the lowest visible transfer angle by almost a factor of four on P while preserving every internal pulse experiment. The detected transfer and the frequency dependence of the internal response are distinguishable measurements.

[Sign records](sector_clock.json) · [Calculation](sector_clock.py) · [Checks](test_sector_clock.py) · [Eight-cut action](staggered_action.md) · [Earlier end clock](../row_15/nine_meter.md)

## What is conserved?

Use the same held ten from 1557806147 to 1557806862. Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`, supplies the path and priorities. The trials are simulations under registered Reciprocal Seam v4. Keep the fixed zero exterior, parked faces, all writes and every electric wait. Holder 9 holds an upper U for N or a lower L for P at release. The hold omits only exchange 8 from the [four continuing counts](../row_15/nine_meter.md#the-two-preparations) per sweep. Choose one lowest stationary duration line in the signed sector at a time.

The end flux F₈ in thirds equals the sum of the first nine charges and the negative of the tenth charge. It is 0 on N and 3 on P. During the hold the eight active exchanges 0 to 7 leave F₈ unchanged. Every internal flux pulse and terminal flux question commutes with it. Consequently a train of any strength has zero matrix element between these sectors. Coherence between them is invisible to this instrument. For any joint input the internal probabilities equal a mixture of the sector probabilities.

In particular, apply exp(iu F₈/3) after each sweep. It multiplies each sector by a scalar and changes **none** of those probabilities. This includes weak slopes, the [inverse interaction](inverse_field.md) and all the source frequencies visible to the [staggered action](staggered_action.md). It holds with the clock and all internal contacts fixed. This extra phase is a supplied control on the held link.

## A local comparison that can fail

Holders 1557806850 and 1557806862 use the [full exchange S](../../SPEC.md#the-local-comparison) on link 8, including the electric write, as a sign measurement. The apparatus must preserve coherence within each answer. Let X equal S on unordered UL and zero otherwise. The terminal pair can report the sign and whether it is UL since the two questions commute.

1. Start in N alone or P alone. Record the binary sign of S before the first sweep. Use the full two projectors (I±S)/2. Keep both outcomes. In particular, do not record the companion charge.
2. Wait n sweeps with exchange 8 parked. Use either u = 0 or the phase control u = .001. At the end read X. Score the product of the two signs, zero outside UL.
3. On fresh copies repeat with exp(−iσπ F₈/6) immediately before the final sign, where σ = +1 starting in N and −1 starting in P. Combine the ordinary score and i times this second score.

The first binary question permits charge transfer to a different sector of the nine. Total charge of the ten and every stock count stay fixed. The apparatus permits interference between two orders of U and L. An unread copy of F₈ between the signs removes that interference and makes both scores zero.

Let the launch r have sweep multiplier exp(−iqᵣ). Label by b the 1,260 lines of the opposite sector. Subtracting the two unnormalized first-answer density matrices gives (Sρ+ρS)/2. At the terminal question only the part of S acting between N and P contributes, because X acts precisely there. The component with a positive colour at holder 9 contributes zero. The quarter turn gives the relative factor −i. The resulting complex reading is

    C(n,u) = Σ_b |⟨b|S|r⟩|² exp[−in(q_b−qᵣ−σu)].

This is a transfer experiment from a sharp charge. It needs no superposition of N and P supplied at launch. A single noncommuting operation could change a population, but cannot show this relative phase with a sharp initial charge and all other operations commuting with F₈. Here the first sign creates the alternatives and the last recombines them.

## Which lines enter?

Define the first line by the **smallest nonzero absolute angle modulo 2π per sweep** with nonzero weight in the stated detector. The table retains its sign. The internal comparison uses flux transitions within one sector at the original eight appointments. The last column ranks the opposite sector's line of least stationary duration by absolute angle from the launch at u = 0.

| Launch | Internal first angle | Transfer first, u = 0 | Weight | Transfer first, u = .001 | Least-duration target at u = 0 |
|---|---:|---:|---:|---:|---:|
| N | −.007262915 | −.001375839 | .000006935 | −.002375839 | +.012760746, seventh |
| P | −.002094689 | −.000797481 | .000054385 | +.000202519 | −.012760746, sixth |

The [source calibration](staggered_action.md#how-many-real-oscillator-coordinates-are-needed) bounds each sweep multiplier error by 10⁻⁹ and the distance of each column to its exact line up to phase by .000071. With .00001 evaluation allowance, a transfer amplitude changes by less than .00016. The first amplitudes exceed .0026 and .0073 in the calculation. The corresponding internal flux elements exceed .051 and .136, against less than .00071 error. Nearest and next absolute transfer angles differ by more than .0007 at both settings. The tested charged control shifts the same identified line. Completeness of the computed spectrum is needed to exclude a smaller line. The few measured delays alone could miss one.

**Independent calibration of the first transfer line.** Use a separate equal coherent sum of r and the selected b, phased to make ⟨b|S|r⟩ positive. Omit the first sign. The same two terminal questions give Z(n) = |⟨b|S|r⟩| exp[−in(q_b−qᵣ−σu)]. This requires supplying that selected pair, as in the [mobile clock comparison](../row_15/mobile_clock.md). Read the angle from −arg[Z(1)/Z(0)], then refine with n = 32 on that branch. At 10⁻⁶ absolute error per real score including settings, the angular error is below 2 asin(√2 × 10⁻⁶/.0026) < .001088 at one sweep. The correct 32-sweep branch is unambiguous since 33 times that bound is below π. Division by 32 gives error below .000034. This resolves even the sign change on P.

## Predict the opposite experiment

Infer the signed change d of the first angle from these two-line records in one direction only. On the **opposite** sharp launch predict C(12,.001) = exp(12i d) C(12,0). All terms rotate together with opposite bias charge. This uses no model for their individual weights and no value of u in the forecast.

| Sharp launch | Original complex score | Controlled score |
|---|---:|---:|
| N | −.025639342 − .005008317 i | −.025577397 − .005315621 i |
| P | +.000980182 + .003364823 i | +.001020489 + .003352819 i |

The forecasts agree within 10⁻⁸ in replay. At the stated precision, allow 2√2 × 10⁻⁶ for the two complex scores plus 12 × .000068 times the initial modulus enlarged by .000002. The total is below .000025 in both directions. A prediction of no change misses by more than .000042 on each. In the receipt each trial lists stops 0, 1, 12, 32, then the two quadratures, then initial signs + and − and the separate calibration, then terminal outcomes + and −. These are probabilities per attempt. Other terminal events score zero. Values use billionths.

## Scope for a coupling measurement

An overall price per stock cancels because the complete inventory agrees. The parked electric term adds 1/3 radian per sweep on P relative to N. Dropping it from one arm changes the transfer phase while leaving the internal response unaffected. Only the experiment with the complete specified phases has the stated readings. Neither the smallest folded angle nor the least stationary duration identifies the lightest charged body in isolation.

[OpenWave row 23](https://github.com/openwave-labs/openwave/blob/43a8491195102d0313f08cfff7d0ba50e6bbec13/MODELS.md#L127) asks how the coupling varies with scale. [The maintainers' answer](https://github.com/openwave-labs/openwave/issues/783#issuecomment-7554634690) permits another mechanism. Relating an onset to an independently measured charged excitation is one way to test the physical origin. The eight internal records alone cannot identify the transfer angle tested here. A neutral response may still depend on oppositely charged excitations with zero net charge. This selection rule neither excludes such a process nor demonstrates pair creation. It concerns a transfer of existing stock between the nine and a companion.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_sector_clock" "$p.test_staggered_action"
~~~
