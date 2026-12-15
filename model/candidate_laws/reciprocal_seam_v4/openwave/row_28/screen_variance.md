# Does a screen entropy fix the strength of a clock response?

**The proposed central number detector cannot supply the required variance on its own at any integer refinement if its word entropy fits in the Level 202 screen.** Its variance is then less than .007263 times the screen entropy. The required fraction is .125. The conclusion concerns this detector family and a specified information budget.

[Calculation and checks](screen_variance.py) · [Numbers and input hashes](screen_variance.json) · [Level calibration](census.md) · [Clock projection](../row_26/ModularDial.lean)

## 2a to 2b · What would have to agree?

Assume a de Sitter vacuum with horizon length L as the unit of length. The [specified area](../../../../../paper/tex_fragments/DISCRETE_SPHERICAL_CAPACITY.tex) and quarter-area entropy give S=4πηL²=N P★/4 in **nats**, with N=20×4²⁰² and P★=1.6309682414. The ordinary coupling in these units is 8π²/S. The proposed homogeneous clock response with lookback log 2 gives π²/C under the [stated calibration](../row_26/ModularDial.lean), so it needs

    C = S/8 ≈ 4.21157 × 10¹²¹,      S ≈ 3.36925 × 10¹²².

For a vacuum word w that an observer can report with probability p(w), write K=−log p(w), H=E K and C=Var K. These depend on exactly which labels the observer distinguishes. If a single word can be decoded losslessly from the screen facts alone, and their entropy is at most S, then H≤S. Independent apparatus randomness or a long series of fresh screens need not satisfy this bound. The [verified record of observer 0](census.md#what-carries-over) ends without a closure seal. It supplies neither these word frequencies nor a measured horizon entropy.

## One comparison already available

On the five Level 4 holders 291–290–481–483–480, use the simulated [signed transmissions](../row_26/boundary_signals.md) from aligned release. The two ends can infer the ten spectral line probabilities pᵢ of the supplied stationary reference. Compare recording a line with resolving its dᵢ equiprobable outcomes. In the latter calculation the reference assigns price −log(pᵢ/dᵢ) to each outcome in that line. This extra resolution is a calibration of the reference, beyond what the endpoint signals alone distinguish.

| Reference word | H | C | C/H including line error |
| --- | ---: | ---: | ---: |
| Ten lines | 2.11231 | .19186 | .090 to .092 |
| 192 resolved outcomes | 5.14538 | .09855 | .018 to .020 |

The replay expands every line and independently bounds the ratio by interval arithmetic using the [±.000011 line tolerance](../row_26/modular_rate.md). Both readings are below 1/8. Even any independent collection of these words with H≤S stays below S/8 because entropy and variance both add. This tests a concrete finite reference. Identifying it as the horizon vacuum would be an extra premise. A uniform word on any fixed number of labels has C=0 regardless of that number.

## The central counts at every resolution

Take C's [proposed frequency bins](../row_26/strip_limit.py) at detector refinement J≥1, with the [four scalar and six Maxwell components](../row_26/modular_dial.py). This is the supplied product thermal reference. J is independent of the sphere level. The replay sums each finite number table including overflow and compares the resulting variance with the [saved calculation](../row_26/modular_dial.json). At J=8 there are 38,400 modes, H=41,074.53 and C=17,238.99. This larger **ratio** C/H=.41970 still leaves an extremely small **total** C compared with S.

For a bin [a,b], the mean occupation n is a positive average of 1/(exp(2πx)−1). Thus β=log(1+1/n) lies between 2πa and 2πb. Report the number capped at M=1+ceil(3J/(2πa)). The overflow probability is t=exp(−Mβ). For the uncapped geometric variable write

    h = log(1+n)+βn,       v = (β/(2 sinh(β/2)))².

Conditioned on overflow the excess is again geometric. Its surprisal has mean h and variance v in addition to the common price Mβ. Collapsing the excess gives

    H_bin = (1−t)h,        C_bin = (1−t)v + t(1−t)h² − 2t Mβ h.

Since n≤1/β, β≥2π·2⁻ᴶ and Mβ≥3J, one has h≤1+log(1+2ᴶ)≤J+2≤Mβ. Hence C_bin≤v≤1.

* **J≤388.** Each component has 2ᴶ bins in each of J low octaves and in each high interval [j,j+1], 1≤j<J. On the latter v≤50 j²/400ʲ using β≥2πj, monotonicity of v and exp(6)>400. Summing this bound over j≥1 gives less than .13. Therefore C≤10·2ᴶ(J+.13)≤.007263 S with strict margin.
* **J≥389.** On octave [2⁻ʲ,2¹⁻ʲ] for 5≤j≤J, h≥−log(1−exp(−β))≥−log β≥(j−4)log 2. Here 1−t>.99. Summing these bins alone gives H>10·2ᴶ·.99·.69·(J−4)(J−3)/2 > 1.899 S. The screen budget already fails.

These inequalities use exact rational bounds in the replay. They require no numerical grid at the large J values. They leave open additional angular channels, a different resolution scheme and correlations absent from the product detector.

## A separate check on assigning one word to every cell

Suppose instead that independent cells each carry an entire word of entropy h=P★/4=.40774206035, exhausting S. This assignment overshoots. For a cell let p be the probability of its likeliest word. Since h≥−log p, p>1/2. The binary entropy of the question “was it this word?” cannot exceed h. At p=.85 it exceeds .418, so p>.85. Conditioning on this yes or no gives the variance bound

    C_cell ≥ p/(1−p) (h+log p)² > .83 h.

The bound follows just from the variance of the two conditional means. Summing gives C>.83 S for any such alphabets. Equal per-cell entropy and independence are strong assumptions. The area count establishes neither. An independent screen calibration needs the distribution of the joint reports on the same vacuum, including which alternatives remain distinct and which correlations survive.

## Replay

From the repository root, run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_28.screen_variance`. The calculation checks the inputs and inequalities. Passing `model/candidate_laws/reciprocal_seam_v4/openwave/row_28/screen_variance.py` directly to pytest also checks the saved numbers.
