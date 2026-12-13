# Does an unseen charged visitor change a later probe?

**With every move funded, the probe returns exactly as if the visitor were absent.** This holds on arbitrary loops under the separation conditions below. A charged visitor can leave a [detectable winding](../tie_loop/README.md) and still have no effect on this probe.

Two changes break that cancellation. The existing rule can refuse an unfunded move. In a separate trial, letting the electric part of one link advance its own phase makes the probe respond to a charged transition. A single independently measured transition predicts the entire frequency comparison. Neither result establishes a running coupling.

[Full eight-site replay](study.py) · [Records](result.json) · [Checks](test_study.py) · [Funded comparison](../COMPARISON.md) · [Payment rule](../work/rule.py)

## The obstruction on any graph

For each oriented link keep its total budget C and represent each joint reading (f,C−f²) by its first entry f. Stock exchanges translate this integer by a charge difference. Consider any finite experiment satisfying the following conditions.

* All reachable exchange alternatives are funded. The only intervening phases are common at fixed C or affine in the signed readings with coefficients fixed by the schedule.
* The two visitors have separate stocks. Their visits may interleave and use the same links. During any visit of one visitor its gates act independently of the other visitor's material records. This excludes direct blocking by a second stock.
* The initial probe and shared-link preparation is the same in the two trials. A visitor can be prepared independently or by permitted visits after that preparation. Ignore all visitor outcomes. Read the probe after permitted visits, without conditioning on a field value or copying the route.

For the proof, extend each integer line outside the funded support. No amplitude reaches any added operation. Fourier transformation on those integer lines turns each shift by d into multiplication by exp(i d θ) for a suitable choice of sign. For fixed angles θ every vacancy exchange therefore acts only on its own visitor. The entire experiment at those angles is a product of the two visitors' unitaries, even when their visits interleave. An affine phase translates the angles by a prescribed amount for both trials, leaving the same factorization along each angle history.

Tracing out the links averages over equal angles on the two sides of the probability calculation. Tracing out the visitor at each angle cancels its unitary. Thus every probe address distribution, including any interference comparison built from these operations, is independent of the unobserved visitor. The argument also allows correlations with that visitor if the initial reduced probe and link records remain fixed. Reading the final electric flux, changing the initial circulation, retaining a visitor outcome or clipping a move can distinguish alternatives. The [single-loop comparison](../tie_loop/README.md) illustrates the first two possibilities.

This is an obstruction to a response mediated solely by the fully funded shifts. It does not cover arbitrary joint detectors, live face dynamics or collisions between occupied stocks.

## A comparison on enrolled contacts

Use release `20261203-electric-seams-v1`, Level 1, seed `2026120113`. The [source check](../work/source_check.py) authenticates the mounted manifest with SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3` and the deposited archive with SHA-256 `7d8e08e1537ba838aebe0c90dc107acd0b1048e784758bcff4c1a42f4b3c0a1e`. Only the graph comes from the archive. The preparation, parking, scheduling, quadrature comparisons and funding are supplied.

Observer 3 prepares the probe. Observer 27 prepares a second single called the source. Give each a fixed balancing chain, respectively 3–0–4–7 and 27–24–2–5. For a colour of charge +1 in thirds use the other three charges −3,+1,+1. For a lower of charge −3 use +1,+1,+1. For a neutral upper use three uppers. Read the running sum of charges along each chain. All other initial fields vanish. Set C=36 on each active link, including its electric square. Park every unused contact.

Apply the [coherent tie](../ties/README.md) once between 3 and 1, preparing an idle and a travelling alternative. In each round use this order.

1. Wind the travelling alternative around 1–18–28–66–25–1, or in reverse, by giving each bond two half visits. The stock returns to 1. The reference alternative has stayed at 3.
2. Bring the source from 27 or 67 to 25 or 66 by whole exchanges on the parking links. Give 66–25 one tie. For the changed phase trial only, apply its specified phase here. Return the source to its parking seats without reading which one.
3. Undo the winding, using whole exchanges in reverse order.

The holders count these matched rounds. After the last round, subtract the probe phase measured on a fresh copy with the source parked and neutral. Apply the inverse tie between 3 and 1 using three half visits. A click at **1** is called the dark outcome, since the probe alone always returns to 3. Keep every trial. The records give the joint probabilities with rows 3,1 and columns 27,67. The dark probability is the sum of the second row. The full replay checks that the remaining flux and reserve readings match these terminal alternatives.

### A refusal is detectable

Use a colour probe and a lower source. Lower C only on 66–25. In a single forward round the source transfer would change its reading from −1 to −4 on the travelling alternative. At C = 9 through 15 the rule fixes this input. On the idle alternative the source transfer from 0 to −3 is affordable. The two source outputs have real overlap 1/2, giving a dark probability **1/4**. At C = 16 it falls to zero. Reversing the winding gives +1 to −2 and zero dark probability throughout. The numbers are predicted by the separately readable reserve threshold. The source stays the same while the threshold moves with the supplied balance.

## What is the smallest extra phase that makes a difference?

Within scalar polynomial phases of one link, degree two is first. An affine phase cannot mediate this response. More generally, if translating f by one always changes the phase by a constant modulo 2π, iteration gives an affine phase modulo 2π on the integer ladder.

As a test outside the funded rule, apply exp(−i γ f²) on 66–25 after its tie, with γ = 1/108 from the [registered electric phase](../../SPEC.md#the-local-comparison). This is an **additional ordered pulse**. The funded register normally removes this relative phase, and the registered trial exponentiates the exchange and electric terms together. The added pulse preserves f² plus reserve. Its actuator and dose are supplied. No coefficient is adjusted to the output.

Let p and s be signed probe and source charges. In a round of direction σ = ±1 with travelling indicator a = 0 or 1, the common link reads

    f = s n − a σ p

where n = 1 for the source on 66 and zero for 25. Subtracting the probe-only phase leaves a relative phase d = γ(s²−2aσps). The term proportional to ps couples the arms. It is absent for either neutral control.

### Independent calibration and elimination

On source-only copies, start at 25. A single visit gives the ratio of 66 to 25 amplitudes i exp(−i d₀), d₀ = γs². Infer it from two interference quadratures including the matching link and reserve. On fresh copies the probabilities of 66 after one and two visits are P₁ = 1/2 and P₂ = cos²(d₀/2). They give the angle gap Ω in [0,π] by cos Ω = P₂/(2P₁)−1. For a lower, d₀ = 1/12 and Ω = 1.5725314343 radians per source visit. The small-phase branch is specified by the trial. Integer visits alone cannot exclude additional turns.

Now predict the two probe outcomes without observing the source. Start the two source vectors v₀ and v₁ at (1,0). In direction σ update each by

    vₐ ← diag(1, exp(−i d₀(1−2aσp/s))) T vₐ,
    T = [[1,i],[i,1]] / (1+i).

For s=0 set the relative phase to zero. After the visits, eliminating the source gives P(1) = ‖v₀−v₁‖²/4. This prediction uses the source-only calibration and the signed charge comparison. The replay checks it against the full funded eight-site evolution.

### Same number and strength of windings at two frequencies

Use four source visits and one winding in each direction indicated below. The sequences have zero sum and identical squared amplitude. Their discrete frequencies are independently defined by the signed turns per matched round. There is no change of waiting profile.

| Probe, source | ++−− at π/2 | +−+− at π | +−−+ at π/2 |
|---|---:|---:|---:|
| Original funded rule, colour and lower | 0 | 0 | 0 |
| Added phase, colour and lower | .001536870753 | .000000597648 | .001542217417 |
| Added phase, colour and upper | 0 | 0 | 0 |
| Added phase, upper and lower | 0 | 0 | 0 |
| Added phase, two colours | .000171448164 | .000000007350 | .000171455513 |
| Added phase, two lowers | .013760888283 | .000047877646 | .013808392210 |

Errors below .00075 per dark probability would distinguish the first two frequencies for a colour probe and lower source in the changed trial. These are computed probabilities. The two π/2 sequences differ by a shift of the drive, so even one quoted frequency does not fully specify the finite comparison.

A check at small γ isolates the kinematics. To first order in amplitude, the two source vectors differ by the sum of the transported projectors onto 66 weighted by 2iγpsσⱼ. Conjugation by the bare tie rotates the traceless part by π/2 each visit. The constant part cancels for a balanced sequence. Consequently

    P(1) = (γps)² |Σⱼ σⱼ iʲ|² / 4 + O(γ³).

The leading term vanishes for the alternating signs. The exact two-dimensional evolution above includes the higher orders. The frequency dependence therefore follows from the independently calibrated transition and a fixed mixed phase. No additional scale-dependent interaction is needed to explain these records. Identifying the lightest charged excitation, its independently calibrated energy and a residual coupling change remains open.

## Replay

Run from the research root. Omit `--mounted` to use the deposited archive alone.

    m=model.candidate_laws.reciprocal_seam_v4.research.tie_response
    .venv/bin/python -B -W error -m "$m.study" --mounted
    .venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_study"
