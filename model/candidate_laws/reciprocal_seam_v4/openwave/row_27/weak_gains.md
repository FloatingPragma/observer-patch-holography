# Can a pair calibrate exchange without matching their gains?

**Yes, with four differences from the same bilateral trials.** Each holder compares its answer with its own private sign as well as its partner’s. The four rates recover the transfer probability even when the two senders and the two receivers have different unknown strengths. Correlated drift across trials can defeat this inference.

[Timing experiment](weak_clock.md) · [Full local apparatus and controls](test_weak_gains.py) · [Area assumptions](weak_area.md)

## 2a · Use both answers from the same contact

Repeat the [weak messages](weak_clock.md) on each successive pair of 288–291–290–481–483–480 on its matched continuing records, including waits. These are simulated follow-ups on Level 4, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Analyse each edge and each appointment separately. No extra visit is needed.

Call the two holders 1 and 2 within a pair. Keep the common colour sign Z. Let ηᵢ be the sender’s replacement fraction and νⱼ the receiver’s read strength. Assume positive stable gains for each role, fresh independent signs, no other signalling path and the stated mixed swap with angle f. Pool both interaction directions b of the auxiliary trits. For each sender i and receiver j subtract the frequency of j answering plus given i's negative tag from the same frequency given i's positive tag. Call this difference Dᵢⱼ. Keep every trial, including all answers of the other receiver. The other tag can be fixed or averaged.

Changing one sender’s tag changes the joint input by (2ηᵢ/3) Z at that holder tensored with the remaining marginal. The local and remote Z readings both annul the commutator term of the mixed swap, by cyclicity of trace. Since tr Z² = 2, for any incident colour preparation, even correlated with other holders,

    Dᵢᵢ = (2/3) ηᵢνᵢ (1−p),      Dᵢⱼ = (2/3) ηᵢνⱼ p  for j≠i,
    p = sin² f.

The two changes are additive. No assumption of independent output answers is needed. Compute

    X = √|D₁₂D₂₁|,      Y = √|D₁₁D₂₂|,      p = X/(X+Y).

Both products have the same gain factor before taking the root. A zero denominator fails the calibration. Significant negative entries would fail the sign model even if their magnitudes gave the expected ratio. The formula recovers neither the sign of f nor a unique unwrapped angle.

## Unequal apparatus and a held control

Use η = 1/4096 and ν = 1/32. Give the holders fractions (η,η/2) and strengths (ν,ν/4). The checks propagate both auxiliary trits and the two stocks on 81 directions, sum over all trit readings and check the resulting differences as operators on all nine input directions, for each other tag. Here entries are divided by h = ην/3 = 1/393216.

| Contact | D₁₁/h | D₁₂/h | D₂₁/h | D₂₂/h | Inferred p |
|---|---:|---:|---:|---:|---:|
| Hold exchange, retain the electric wait | 2 | 0 | 0 | 1/4 | 0 |
| π/6 control | 3/2 | 1/8 | 1/4 | 3/16 | 1/4 |
| Registered π/4 | 1 | 1/4 | 1/2 | 1/8 | 1/2 |
| Reversed sign −π/4 | 1 | 1/4 | 1/2 | 1/8 | 1/2 |

An absolute error at most h/160 on **each hit frequency** gives error at most h/80 per difference. Every nonzero entry exceeds h/16, so each has relative error below 1/5. For the live settings the odds X/Y are therefore multiplied by a factor between 2/3 and 3/2. The p intervals are [2/11,1/3] and [2/5,3/5]. For the hold, X/Y ≤ 1/19 so p ≤ 1/20. These are sufficient precision targets for this example. Arbitrarily weak senders cannot support a fixed absolute tolerance.

## Why gains must be stable within each comparison

Set c = 3−√8. On the π/6 control, choose with equal probabilities sender fractions η(1,c) and reader strengths ν(c,1), or their simultaneous reversals. The choice is independent of the tags. Each setting separately returns p = 1/4. Pooling the settings gives diagonal differences (3c/2)h and remote differences (1+c²)h/4. Because 1+c² = 6c, **all four differences** agree with a registered half exchange using equal sender fractions 3cη/2 and equal receiver strengths ν. The example matches these differences only. Recording the setting and comparing within each setting recovers the original transfer.

## 2b · What the timing test gains

On the registered visits the two remote contrasts establish statistical influence in both directions under the [locality and window assumptions](weak_clock.md#2b--what-time-comparison-survives). The extra comparisons check contact strength without equating gains between holders or between appointments. The causal interval already follows from the directed influences. This calibration supplies no proper duration per count, no signal flight time and no bound on source disturbance without separate upper bounds on η and ν.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_weak_gains"
~~~
