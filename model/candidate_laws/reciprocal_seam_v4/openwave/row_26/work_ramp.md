# A common phase change can convert the branch

**Two launches with equal initial velocity and equal proposed momentum give opposite changes in the first transfer.** A separate setting converts one launch entirely into the other while keeping both normalized quantities fixed. The change in the score of the whole six-holder guide is 16√3/9. Thus the supplied phase ramp alone cannot calibrate a mechanical impulse.

[Travelling preparations](work_translation.md) · [Full colour tests](test_work_ramp.py) · [Regional score](pair_extension.md)

## 2a · What to measure

Use 288–291–290–481–483–480, indexed 0 through 5, Level 4, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are calculated follow-ups with the exterior held, equal charges and one marker. B serves 01,23,45 and A serves 12,34. Each participant counts continuing records including waits.

Launch the [specified branch](work_translation.md) at pitch k with sign b. Immediately before B, phase marker colour 2 at holder j by exp(iδj), with the same δ for both preparations. No spinor is retuned. On separate copies 290 compares its marker populations just before and just after B. Write J for three times the decrease and d = √(1+sin²k). This measures a transfer through 23 with the original cell normalization. The two-site turn gives

    J(δ) = b [sin k + sin(k+δ)]/(2d).

Indeed the two marker probabilities in the difference are (1+b sin k/d)/6 and (1−b sin(k+δ)/d)/6.

| Launch | J(0) | J(−π/4) | J(+π/4) | Positive minus negative |
|---|---:|---:|---:|---:|
| π/6, + | 1/√5 | .107859 | .655582 | +√(3/10) |
| −π/6, − | 1/√5 | .655582 | .107859 | −√(3/10) |

Absolute error below .04 on each of four population rates suffices for the signs. A general ramp creates a superposition of branches. Interpreting this first transfer as the velocity of one outgoing particle would lose that distinction.

## Resolving both branches

Use the pitch K = k+δ. For K outside the central interval use K modulo π, exchanging the two components of the input spinor for an odd multiple of π removed. This accounts for the factor (−1)ʲ. Write D = √(1+sin²K). In even, odd address order within a B pair the branch observable is

    [ sin K    exp(−iK) ]
    [ exp(iK)   −sin K ] / D.

On fresh copies apply a supplied phase π−K to colour 2 at each odd holder, then an isolated B turn. Repeat with phase arccos(−sin K/D) then another B turn. Read the marker position. Even means + and odd means −. Multiplication of the two phase and turn matrices gives the displayed observable. These two extra analyser visits are separate from the free release.

If K needed no folding, the probability of outcome σ = ±1 over all three cells at launch is

    Pσ = [1 + σ b (1+sin k sin K)/(d D)]/2.

This is the spinor overlap. One can also stop after a free B then A, before applying the analyser. Only the central cell has both unreflected amplitudes. Its two probabilities **per attempt** are P₊/3 and P₋/3, since the two components there have acquired only their separate return phases. The other two cells account for 2/3 of attempts. The test keeps them all. For the first row of the table the + fractions at launch are .876920 and .977011 for negative and positive ramps. For the second row they are .022989 and .123080.

## A held conversion and its cost in score units

At k = π/4, b = +, use δ = π/2. The entire launch becomes the mode at −π/4, b = − up to common phase. Its spinor is exchanged by the folding above. The reverse conversion uses −π/2. Both pure modes have d = √(3/2), proposed momentum b sin k = 1/√2 and J(0) = 1/√3. Applying the **same positive ramp** to the second input instead gives + and − fractions 1/3 and 2/3 at π/4 and first transfer zero. On the returned central pair those fractions give 1/9 and 2/9 per attempt. Error below 1/18 on the central + rate separates this result from the clean conversion.

Read all six local scores before B on further copies. Let q,m be the [central scores](work_translation.md), multiplied by three as there. The four interiors repeat the same two scores. The end readings are twice the adjacent odd probability each with opposite momentum signs. Hence the full scores immediately after the ramp, using the **unfolded** argument, are

    Q = 2q/3 + 4[1−b cos(k+δ)/d]/6,       M = 2m/3.

For the clean conversion q changes from 3−√3 to 3+√3 and m = q/√3 at both stops. Thus Q = 8q/9 changes by 16√3/9 and M changes by 4/3. The measured contrast weight q/d changes by 2√2. A marker still counts once. The inferred weight cannot be treated as a fixed number of identical constituents through this operation.

**2b · Scope.** The operation supplies a colour phase gradient. Current and branch comparisons determine its response and the finite score changes. There is no measurement of mechanical work exchanged with the device. An inertial mass inference would need an independently calibrated momentum transfer, a clock and range calibration and an account of conversion into other modes. The [return phase comparison](work_translation.md) tests the time-generator identification separately.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_work_ramp"
~~~
