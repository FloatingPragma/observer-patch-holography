# Calibrating the wave with one local sender

**Observer 290 can change 291’s next colour report and 288’s report one count later.** One contact gives both complex coefficients needed to predict the [four currents](cell_current.md). A separate comparison with no intermediate measurements checks the phase after two contacts and cancellation of a return after three.

[Calculated probabilities](local_wave.json) · [Replay](local_wave.py) · [Independent full-colour checks](test_local_wave.py) · [Unconditional comparison](local_contrast.md)

## 2a · One contact

Number 288–291–290–481–483–480 from zero. Use the [same Level 4 preparation](dispersion_survey.md), release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. All colours have equal charge. The held exterior and priorities stay fixed. A serves 12,34 and B serves 01,23,45. Each holder counts continuing records including waits. Use fresh copies for every setting and stop.

Start with I/729 + tD at t=1/128, where D is any of the [five marker launches](../row_26/six_radii.md) less the dephased launch. All five have the same diagonal, hence every initial colour at 291 has probability 1/3. Only 290 emits. The supplied reset replaces its colour by (|1⟩ + s|2⟩)/√2 with sender sign s=±1. This consumes the old local preparation and its correlations. Supply a common phase reference for colours 1 and 2. The launch involves no extended wave.

For the calibration, 291 records its own initial colour before A. After A either 291 or 290 measures X or Y, with ± rays (|1⟩ ± z|2⟩)/√2, z=1 or i respectively. Score ±1 on those answers and zero on colour 3. Also score zero when the initial answer at 291 differed from 1. Keep every trial. For each detector take the difference of the signed scores between the positive and negative launches, divided by twice the initial frequency 1/3. Combine the X and Y results as real and imaginary parts.

| Detector | Complex answer | Meaning in the one-marker sector |
|---|---:|---|
| 290 | α=(1−i)/2 | Stay |
| 291 | β=(1+i)/2 | Transfer |

For example 291 sees the initial 1 and the final positive Y together with probability 1/4 on the positive launch and 1/12 on the negative. No reply from the sender is needed during the experiment. At zero contacts its colour distribution is independent of the sign. If 291 ignores the initial answer, the contrast becomes 1/2 on X and zero on Y. Conjugating the turn then gives the same reading, whereas the retained Y answer changes sign.

**Reason.** On the initial 1 the pair after the turn is proportional to |11⟩ + s(α|21⟩+β|12⟩) in sender-first order. The two local quadratures read its coherences with |11⟩. The common electric phase cancels. An unconditioned receiver averages over all three initial colours, leaving the real transfer probability alone for this pulse.

## A prediction from the local record

All active links use the same registered turn. Put α on the diagonal of the two-site B matrix and β on both off-diagonals. For the cross-cell A(k) keep the diagonal and use −β exp(∓ik) on the upper and lower off-diagonals. This uses the same repeating interior and pitch convention as the [independent survey](dispersion_survey.md). Form U=iA(k)B. On each eigenvector v of U compute |(Uv)₁|²−|(Bv)₁|² using the first component in the cell. The [current identity](cell_current.md#1--why-the-current-is-a-derivative) identifies these differences with opposite phase derivatives.

The one-contact data predict magnitudes **.678598, .654654, .577350, .447214** in cell and sweep units at π/4, π/3, π/2 and 2π/3. The tests compare all four against the independent fixed-input reconstruction. This inference assumes the common turn and its repeated interior. It uses no fitted delay.

## A later reading at 288

Repeat the single-site launch with **no initial read at 291 and no intermediate measurement**. At count one 288’s X and Y outcomes are independent of the sign. At count two 288 uses just its own terminal result. Half the signed-score difference on X is 1/4 on dephased, middle, inner and even inner. On outer it is **1/4 + 1/3072**. On Y it is zero on all five. These are unconditional results. The calculation traces out all but 0,1,2 at launch and the independent test uses all 729 words. Only the outer launch leaves a nonzero coherence D₀₁ on this path after the sender reset. The X result is 1/4 − tD₀₁/2. The outer excess survives absolute errors below 1/12288 per outcome probability.

The phase needs an additional comparison. At the terminal count retain the local X or Y score at the chosen receiver multiplied by the indicator that **all five other holders** report colour 1. This can be computed when they later compare logs. Use the same sign difference as above with denominator 2b. Calibrate b by sending colour 1 on fresh copies and counting all six final answers equal to 1. Here b=1/243 because the initial diagonal is uniform and the turns conserve all colour counts.

To see why this works, write the reset environment as σ and the all-1 environment word as e. Subtracting the two launches gives (|2⟩⟨1|+|1⟩⟨2|)⊗σ. The complex terminal score reads twice the coherence between the all-1 word and one marker at the receiver. Only the all-1 word can evolve into itself. The single-marker side of that coherence must therefore start with the sender marker and the same environment e. Its coefficient is σₑₑ=b. Division recovers the impulse amplitude relative to the all-1 word, even in the mixed background.

| Count | 288 | 291 | 290 | 481 | 483 | 480 |
|---|---:|---:|---:|---:|---:|---:|
| 1 | 0 | β | α | 0 | 0 | 0 |
| 2 | i/2 | 1/2 | −i/2 | 1/2 | 0 | 0 |
| 3 | i/2 | α | 0 | α/2 | β/2 | 0 |

Thus 288 measures β²=i/2 with the common reference. The return to 290 at count three is α³+αβ²=0. Keeping the paths distinguishable instead would give a summed intensity 1/4. The two 288 readings compare different observables. A local hit measures sign transmission through the whole background. The six-holder comparison extracts the coherent one-marker response.

The receipt lists the positive and negative launches in order, then count, site, X or Y and detector sign for the terminal comparison. Add the source-specific offset for each count and site to every corresponding dephased probability. The initial comparison uses initial colour, launch sign, sender or receiver, axis and detector sign. All missing probability carries score zero. At absolute error ε per joint outcome and in b, each reconstructed quadrature costs at most 3ε/(b−ε) for ε<b. The small reference probability therefore makes the six-holder reading more demanding.

## 2b · Scope

The receiver sees a causal sign change on its local record. The reconstructed derivative is calibrated in two-site cells per two-count sweep. One early arrival does not determine a packet velocity, proper length, elapsed time in seconds or a flight through a spherical volume. The comparisons here consume a source copy and cannot establish how that source changes the surrounding geometry.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$m.local_wave"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_local_wave"
~~~
