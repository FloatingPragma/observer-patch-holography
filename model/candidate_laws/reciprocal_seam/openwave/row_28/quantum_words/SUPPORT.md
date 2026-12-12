# What can the whole group recover without error?

**A finite number of sharp closed field writes adds no zero-error messages to these terminal readings.** Conditional on the same primary signs, observers have exactly one guaranteed message without the exposure counts. Exposing the counts gives at most four classes per grant. This is a restriction on a combined record, even when all observers can pool their outcomes and the receiver can use any joint measurement of the outgoing field.

[Comparison code](support.py) · [Recorded bounds](support.json) · [Terminal setup](../terminal_capacity/README.md) · [Compound support criterion in the paper](../../../../../../paper/tex_fragments/PUBLIC_RECORD_CAPACITY.tex#L99-L126)

## The observers and the allowed choices

Fix the preparation, charts, stocks, routes, offers, priority and grant identities of the [terminal comparison](../../../coupled/coupled_run.cpp#L226-L290). Grant the sender all k strict primary signs as freely selectable and perfectly retained. This overstates what random births can write. Give every granted station a choice of any of 157 terminal trials. Repeated queries keep a single trial choice per grant. A separately selectable trial with another visible count is another channel. The receivers compare the analyzer settings, both arms (including both bits on formed stocks), and all four hand clicks. Hold the settings fixed or let the receiver choose them. Use the fresh conditional draws of that comparison. In one control the receivers also read both exact exposure counts. Never send the trial number, private coins or a variable stop time.

Add a separate field channel with a common clock window, fixed finite number of copies and common ground in the same Gauss sector. Any finite sequence of sharp returned stock circuits and free comparisons is allowed on each. They can depend on the message and terminal outcomes. Only radiation is read, with no external command or intermediate which-path record. The terminal arms use their own matched preparations and trace their links out. Their discarded fields are not inputs to this channel. The receiver may pool the final copies and condition the measurement on all terminal outcomes. The granted field choices extend the [nine-word experiment](README.md). In this result **zero error** means correctness on every allowed word for every admitted continuation, including this joint readout.

## One possible common record suffices

1. At a held station, blade 22 gives two fair arm bits whatever trial is chosen. At a formed station, choose axes 0,0. On either route the two self bits and two agreement bits are fair. Each clock click has probability at most 1/6 + 1/(4√3) < 1/3. Taking both material outputs zero and no hand clicks therefore has conditional probability above (2/3)⁴/16. With the registered random analyzer choices the *specified* common event, including the chosen analyzer, has probability greater than 1/729 for either stock type. This event sums over ancillary collar and unused setting bits. Revealing those independent coins can reduce the probability of a single transcript but preserves common support.
2. Even a receiver that fixes the analyzer can encounter a common outcome. On the deposited table and for every chart and setting, maximize over two-bit outputs the minimum probability over all trials. The [bounds](support.json) are above 0.18 for held arms and 0.05 for formed agreement bits, before the two independent formed self bits. On a different formation route a disabled correlator gives two fair agreements. The replay takes products of downward-rounded factors on a grid of 10⁻⁸ and checks all 2,880 and 1,080 chart and setting pairs. All 18,840 chart and trial choices allow no hand clicks. For finitely many queries, even adaptive ones on fresh arms, follow the common output at each step. The setting chosen by the receiver after a common past is the same. The resulting transcript has positive probability for both messages.
3. Conditional on that transcript, each sharp radiation history leaves a coherent field up to phase. A displacement adds an amplitude, and a free comparison rotates it. For two histories the squared overlap on all copies is exp(−Σ‖αᵢ−βᵢ‖²), **strictly positive** at finite displacement. Classical mixing of histories cannot help. A decoder successful with certainty on a mixture must be successful with certainty on every positive-weight component. Two pure components with nonzero overlap cannot produce disjoint outcomes of any such decoder, by the binary discrimination bound in the [timing calculation](README.md). Arbitrarily small overlap is sufficient here.

Two messages with the same signs and, when visible, the same exposure labels therefore cannot be in a zero-error code together. This applies to the indicated extension of the terminal interface. It requires a common allowed continuation and conditional support, including fresh sampling. One frozen pseudorandom seed does not establish this support. The [finite counting step](Window.lean) needs no product assumption across messages.

## One control changes the answer

On the Level 202 active charts 30 and 31 the first count is 96, 97, 98 or 107. The second adds a fixed chart-dependent offset. Trial numbers 0, 1, 25 and 2 realize all four choices. With free trial selection, one exact count per grant and retention through readout, the upper bound is attained simply by that count. Removing it leaves a shared possible clock output, even with arbitrarily many finite repeats. A decisive comparison at 99% reliability can behave differently.

For g grants the two bounds on alphabet size are 2ᵏ and 2ᵏ 4ᵍ. Under the release census, even crediting every strict birth in the halo to the reporting core, k ≤ 4,107,926, g = 16,915,901 and C = 93,721,681 reporting owners. The corresponding log sizes divided by C are at most **0.030382** and **0.280595** nats per owner. On the entire sphere without counts, k ≤ C/2 by disjoint births, hence at most **0.346574** against the proposed **0.407742**. The core density is not extrapolated. Release `20261203-electric-seams-v1`, Level 202 radius-7,904 manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The table, summary and Level 1 pilot are checked by [the replay](support.py).

A coherent recombination of alternative matter histories, fields in distinct charge sectors, or retained labels of further comparisons could change the support. This argument cannot exclude those writes or bound nonzero-error capacity by the same numbers. The [horizon implication](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean#L32) requires an independently calibrated area belonging to the observers’ actual horizon. No compression of these transcripts supplies that identification.

## A sky test of the restricted interpretation

Suppose, for a falsification test, that **these readings without the counts exhaust the public horizon information**. Drop the proposed pixel calibration. Hold the level and the [physical unit conversion](../../../../../../model/cosmology.py) fixed. Let σ be the recoverable nats per owner, C = 20·4²⁰², ℓ the supplied Planck length and c the speed of light. If the shared information equals the horizon entropy on the de Sitter branch, [the finite area implication](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean#L66) gives

    Λ = 3π/(Cσℓ²),     HΛ = (c/ℓ) √(π/(Cσ)).

The most generous positive σ = ln(2)/2 would already give **Λ ≥ 1.25981 × 10⁻⁵² m⁻²** and **HΛ ≥ 59.9465 km/s/Mpc**. Smaller positive rates of information raise those floors. Zero entropy is incompatible with a finite positive horizon area. No galaxy distances enter these floors. The ceiling need not be attainable. This is a counterfactual test of channel completeness, not an alternative determination of the cosmological constant.

The [Lean checks](Window.lean) separate three steps. Theorem `rate_product` uses the same-horizon area implication and the vacuum clock to give HΛ² σ C ℓ² = π (c L)², where L = 30856775814913673000 kilometres per megaparsec and c is expressed in metres per second. With the supplied central length ℓ = 1.616255 × 10⁻³⁵ m and π > 3.14159, `unit_margin` gives HΛ² σ > 1245.443. Using σ ≤ ln(2)/2 < 0.346574, `sky_bound` gives HΛ > 59.9465 and 147.05 HΛ > 8762 km/s. The unit choices, the record interpretation, the elementary bounds on the two constants and the empirical ceiling are separate inputs. The decimal rate floor uses more places than this certificate.

Compare that lower bound with the [thirteen-distance projection](../acoustic_scale/README.md) on flat dust plus constant vacuum. The angular and redshift records constrain HΛ times an acoustic ruler. They cannot select HΛ without the ruler. Divide the outward-rounded product ceiling by the lower rate. Equivalently, at a fixed ruler r and product ceiling U the same data require σ ≥ (ln(2)/2)(59.946585… r / U)² in the indicated units.

| Reduction of overlapping data | Maximum possible ruler under this interpretation | Required σ at 147.05 Mpc, rounded down | Direct χ² at the floor, 145 Mpc and matter fraction 0.285 |
| --- | ---: | ---: | ---: |
| [DESI DR2 II](https://arxiv.org/abs/2503.14738) | 148.336 Mpc | 0.34059 | 13.252 |
| [DR2 IV forest replacement](https://arxiv.org/abs/2607.27410) | 146.151 Mpc | 0.35085 | 18.629 |

At the **supplied** 147.05 Mpc, the replacement excludes this interpretation across all matter fractions in the 95% region (χ² ≤ 22.36203249). The original reduction admits the floor at matter fraction 0.275 with χ² = 17.948. With 145 Mpc both admit the floor. The two witnesses were selected retrospectively. Their role is to test the discrimination of the comparison. The [test](ruler.py) checks the data hashes, compares the predicted vector directly with each covariance and uses the deposited outer bound for exclusion. Neither reduction measures the ruler independently. The experiment does not reject OPH or a free ΛCDM fit. A different horizon channel or distance history changes the inference.

From the repository root run the following with the project Python environment. Compare the two printed readouts with [support.json](support.json) and [ruler.json](ruler.json).

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28
python3 -B -m "$m.quantum_words.support"
python3 -B -m "$m.acoustic_scale.project"
python3 -B -m "$m.quantum_words.ruler"
~~~
