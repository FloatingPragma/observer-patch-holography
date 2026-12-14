# Can one local conservation law predict three regional entropy slopes?

**Yes, for three nested measurements that observers can make on the same release.** Signals on one set of copies predict the entropy slopes of all three registers measured on other copies. A control preserves the total exchange score and changes every slope. The construction puts the flat-ball weights into the measurement settings. Whether an independent spatial survey gives those weights and areas remains an open test.

[Replay](regional.py) · [Nine-channel frequencies](regional.json) · [Tests](test_regional.py) · [Local current](source_transport.md) · [Signals](first_replies.md) · [Einstein hypotheses](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L254-L293)

## 2a · One instrument with three nested records

Use the [Level 4 experiment](first_replies.md#2a--three-paths-and-two-kinds-of-trial) at the A origin, same equal-charge preparation and fixed exterior. The five holders 291, 290, 481, 483 and 480 count from their agreed release. The receipt includes the run manifest hash and pins the separate first-arrival measurements. All altered launches and terminal measurements are simulated follow-ups.

Give these holders proposed signed positions −2,−1,0,1,2. For radii m = 1,2,3 use six times the [flat-ball weight](shell.md), Tⱼ = 6 max(m²−j²,0)/m. A setting selects one of 190 equally likely tickets. Each ticket fixes the holder and one terminal comparison, with a place in a fixed order for that comparison. The largest register keeps every ticket's answer. Each smaller register keeps the first specified number per comparison and records a deterministic skip on the rest. The setting is always known. Thus all three answers are functions of one record.

| Radius label | T in holder order | Active tickets D | Skips |
|---|---|---:|---:|
| 1 | 0, 0, 6, 0, 0 | 18 | 172 |
| 2 | 0, 9, 12, 9, 0 | 90 | 100 |
| 3 | 10, 16, 18, 16, 10 | 190 | 0 |

For each end allocate 2T tickets to the adjacent pair. For each interior holder with upcoming active link a and other link b, allocate T to a and 2T to b after an isolated turn at a. This last operation is a supplied terminal analyser on the triple. The continuing release stays unchanged. Resolve the selected pair into all six even and three odd channels in the same basis as the [five-visit instrument](first_replies.md#one-stationary-information-balance).

Put q in holder order, with each component the [local score](source_transport.md#1-and-2a--what-flows). Conditional on an active ticket, the mean odd probability is p = T·q/D. On the [common reference](overlap_reference.md) the probabilities are uniform inside each sign with odd sum p₀ on every ticket, including the isolated-turn measurements. The receipt checks all eight distributions. The conditional Shannon entropy H of the complete register including skips therefore obeys, at this reference,

    δH = (s/190) T·δq,       s = ln[(1−p₀)/(2p₀)].

All three use the same normalization. The q currents cancel internally for the unweighted total. For these regional weights the change per visit is the sum over links of the current times the right weight minus the left weight, by local continuity. The records can therefore distinguish redistribution from a change of total.

## Predict the entropy slopes before opening the channel table

On separate copies use [six first replies](first_replies.md#where-is-the-difference) to read q. The table gives nats per unit mixture away from the common reference. The tests compare the prediction to the derivative obtained from the recorded nine-outcome distributions and to central differences of their entropy.

| Direction | 1 | 2 | 3 |
|---|---:|---:|---:|
| Uniform | .00436784 | .02183922 | .04610502 |
| Second harmonic | −.00030450 | −.00459799 | −.01323797 |
| Matched total | .00083481 | .00184851 | .00123234 |
| Minus launch | .00570405 | .00246420 | .01581763 |
| Plus launch | .00570405 | .00246420 | −.00734332 |

Set the uniform fraction in the second harmonic by (Q_ref−Q_harmonic)/(Q_uniform−Q_harmonic) ≈ .24384191. This holds Q fixed by linearity. A detector that keeps only Q predicts no difference. The measured regional slopes are positive and the largest occurs on the middle register. This is a **signed redistribution** of the source. The two coherent launches instead have the entire score difference at 480, invisible to the smaller registers at this origin.

The absolute coefficient sums for T·q in the fast reconstruction are 42, 174, 286. With absolute error ε per match rate, a contrast-derived r costs 8ε. At ε = 10⁻⁵ the prediction error for a difference between two preparations is below .000133 nats for every region, using calibrated s. This suffices for the matched comparison, including the decrease from the second to the third. Preparation and calibration errors must fit the same budget or enter separately.

## What a boundary receiver can recover

Let C̄ = (1+3p)/8 from the reply records. At count four this uses signed arithmetic. For T = (a,b,c,b,a), a nonnegative combination of the first nine settings would require the coefficients of M₀ and R₀ to be nonnegative. The [unique dependence](reply_design.md) lets these two coefficients change only by opposite amounts. Their sum before dividing by D is 2(a−c), strictly negative on each row.

For the innermost region this persists at every age. The [stationary marker control](reply_design.md#why-keep-the-position-or-control-its-probability) gives values u = 1/5−1/72 and v = 1/5+1/36. At any age each r is either u or v, but the required p is (4u−v)/3 < u. A [longer positive sampling protocol](long_lottery.md) works for the two larger regions. These distinctions concern pooling identical tag instruments. The signed estimate uses observable rates throughout.

Use the [three-holder conversion K](prompt_balance.md) and P = (D/190) K/C̄. With Δ relative to the reference, the [scalar bound](ReplyBalance.lean) applies to the active tickets. Multiplying by their share gives

    δ(H+P) = 0,
    Δ(H+P) ≤ −(D/190)(2−3s)(Δp)².

This construction fixes the sampling and conversion in advance. The balance is partly structural because both instruments see the same q. H here is the entropy of the specified conditional outcome register. It need not equal the entropy of a full set of simultaneous site readings, or of a spatial region chosen by an independent instrument.

## A prediction for an independent fixed-volume survey

For a [stationary change on the common plane](live_source.md), write x and y for the outer and inner odd rates. Applying qⱼ = 7mⱼ−2(pₐ+p_b) to the three branch readings gives

    q = (2x, 2x+y, x+2y, 2x+y, 2x).

Hence the three slopes are proportional with one common factor to T·δq. A uniform change gives the ratio 18 ∶ 90 ∶ 190. Keeping Q = 9x+4y fixed gives δq proportional to (−8,1,14,1,−8), so the ratio becomes **42 ∶ 93 ∶ 62**. Those two directions span the response. If the same positive η converts proper-area changes to minus these slopes at fixed proper volumes, then every such stationary variation must satisfy

    27 δA₃ = 88 δA₂ − 155 δA₁.

This predicts the third area derivative from the first two without fitting the coupling. If the three assignments have respective absolute errors e₁,e₂,e₃ in entropy units, the [formal bound](ReplyBalance.lean) allows at most 155e₁+88e₂+27e₃ for the discrepancy after multiplying by η. For example, on the matched transfer the middle area must contract more than the outer one, even though total Q is unchanged. The comparison needs areas measured independently of these tickets, plus evidence that the variations actually preserve the three volumes and the calibrated reference. It addresses variations, leaving the area zeros undetermined.

**A limit on the leading stress interpretation.** Even if the three true radii are unknown, an exact common leading [small-ball term](nested_stress.md) at one event would require the same ratio of outer to inner slopes for both changes. Suppose each predicted slope differs from its register value by at most a fraction e of that value. Matching both ratios requires

    (190 × 42)/(18 × 62) ≤ ((1+e)/(1−e))²

for 0 ≤ e < 1. Thus even e = .45 fails. A common spatial distribution with a varying profile can give these readings, but a pointwise leading approximation at these scales needs large corrections. The example makes no claim about arbitrarily small proper regions.

## 2b · A geometric control that fails

If these are **absolute** flat reference areas up to a common gain and offset, the three P values must be affine in 1,4,9. Instead they are proportional to D. The combination 5D₁−8D₂+3D₃ is −60, where the area rule requires zero. A differential calibration using independent reference areas remains possible. The [four-station survey](../row_27/beam_chain.md) tests an independent optical assignment.

This proves a shared, conserved source for the three **chosen record derivatives**. Neither the chord placement nor the regional weight was inferred from clocks and light. For G2 and G3 identify q with the properly normalized material action response including stress and flux on that same survey. For G4 hold proper volumes fixed and measure whether the independently reconstructed area derivatives satisfy η δA = δP. These comparisons, the other observer directions and control of the limit remain open. No independent gravitational acceleration or rest mass has been inferred.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.regional"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_regional"
~~~
