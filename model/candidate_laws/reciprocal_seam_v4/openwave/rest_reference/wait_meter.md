# How much does a contact cost relative to waiting?

**Three terminal charge probabilities recover a signed energy difference on
each of 108 settings.** A fourth checks which contact paid it. On the
enrolled v4 guides the two contacts agree. A common cost per lower on every
write, including waits, is invisible.

[Experiment](wait_meter.py) · [Rates and controls](wait_meter.json) ·
[Table](mass_table.csv) · [Replay](test_wait_meter.py) ·
[Error certificate](test_wait_interval.py)

## 2a · How the holders compare

Use the [one-lower guides](sharp_return.md) on Level 202 r13952,
release `20261203-electric-seams-v1`, campaign `20261213-v4-r13952-01`,
shot 0, seed 2026120202, manifest SHA-256
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
The archive supplies the wiring. These are simulated follow-ups after
handoff with the same balanced exterior. One write is one continuing
local record for each participating holder, including a wait. Compare
matched stops on fresh copies without a read between launch and stop.

On entry 1235 use holders 1370901796, 1370901816, 1370901768 and
1370899727 at seats 0,1,2 and 7. Use the corresponding seats on the
other eight paths. Put the lower in a definite place with its
[matching electric writes](mass_table.md#which-records-to-join).
All other seats are vacant. Count every trial.

1. Launch at 0. At write one ask 1 whether it holds the lower. Call the probability p.
2. Launch at 0 again. Ask 0 the same question after three writes. Call this L.
3. Launch at 7. Ask 7 after three writes. Call this R.
4. Reserve a trial with only 0,1,2 enrolled. Launch at 2. Ask 2 after
   **four** continuing writes. It waits through the first 0–1 contact.
   The remaining sequence is 1–2, 0–1, 1–2. Call its return T.

If the lower stays at the end it waits on the middle write. If it
moves inwards and then comes back it samples an active contact instead.
The two alternatives interfere in the return probability. This gives a
phase reference without prescribing a coherent combination at launch.

## 2a · Infer a signed price

Subtract the electric price of an even seat. The odd prices at 1,5,7
are 2b, 2b, 2sb. Supply s=−1 for the four-seat pattern and +1 for
the others. The orientation is a calibration. The reader receives no
value for b, the positive exchange strength g or a common extra price
F paid by the lower on matched contacts only.

With λ=g+F, the [contact](../../SPEC.md#the-local-comparison) in even,
odd order has diagonal entries λ, λ+2b and off-diagonal −g.
The bottom relative to waiting at an even seat is K=λ+b−ω where
ω²=g²+b². Set r=1−p. On the short branch 0<ω<π/2 the two diagonal
amplitudes after removing the mean phase are a and its conjugate, with

    a = cos ω + i b sin(ω)/ω = √r exp(iθ)
    p = (g sin(ω)/ω)².

The left return amplitude up to common phase is
a² − p exp(−i(λ+b)) conjugate(a). At the right the outer visits
use sb and the wait costs 2sb. The inner contact uses b.
Taking squared moduli gives the same inversion at either end.

    A(x) = arccos[(r²+p²r−x)/(2p r^(3/2))]
    α = A(L) = λ + b + 3θ
    β = A(R) = λ + (1−2s)b − (1+2s)θ
    (α−β)/2 = s b + (2+s)θ

Use the displayed angles in (0,π). At fixed p, ω=arccos(√r cos θ)
and b=ω ω′, with the derivative taken in θ. Then

    ω′ = √r sin θ / sin ω
    b′ = (ω′)² + ω cot(ω) [1−(ω′)²].

For |θ|<π/2 and 0<p<1 this derivative is strictly between zero
and one. Both candidate functions 3θ+b and θ−b are strictly increasing.
The given orientation and short branches select one root on the tested
domain. Recover g=ω√p/sin ω, F=α−b−3θ−g and the two contact costs

    K₁₂ = α    − 3θ − ω
    K₀₁ = A(T) − 3θ − ω.

The second equality uses the identical even prices at 0 and 2.
In the reversed trial the active pair in the middle is now 0–1.
The initial idle write has a common phase on that sharp preparation.
The [three-seat replay](test_wait_trimer.py) checks the registered
order independently on all 36 uniform settings. The other patterns
have the same first three prices up to a common constant.

## 2a · Results and controls

| First field f | L | K₁₂ and K₀₁, radians per write |
|---|---:|---:|
| −3 | .08029740 | −.042771133 |
| −2 | .10885370 | −.014011684 |
| −1 | .14229971 | +.013766094 |
| 0 | .18005420 | +.040562201 |

The recovered contact costs agree with the separately calculated
two-site minimum relative to storage within 2·10⁻¹⁴ on all 108
settings. This checks the same simulated generator. At 10⁻⁸ absolute
error per probability the 128-bit interval calculation bounds the
K₁₂ error by 2·10⁻⁷ for s=+1 and 1.5·10⁻⁶ for s=−1. In the native
case T and L have identical ideal probabilities. The same angle box
covers a separately measured T, so the bounds apply to either price.
These are numerical requirements with the stated preparation and
orientation. They exclude neither angle aliases outside the branch
nor other preparation errors.

* Adding .006 to every matched contact raises both inferred prices by
  .006. Charging only 0–1 leaves the three original rates unchanged.
  The reversed trial raises just K₀₁ by .006. The first three rates
  alone cannot identify the price at the first contact.
* A [permanent surcharge on seats 0 and 1](test_wait_counterfeit.py)
  can reproduce the fitted three probabilities while moving the true
  first price by over .0055 from that inference. Ask 2 for its return
  at write two. The common-contact model predicts r². The permanent
  surcharge misses by more than 6.46·10⁻⁶ across the 108 settings.
  Mirrored fields also distinguish the alternatives.
* Adding 2.37 per lower **on every write including waits** changes
  none of these rates. It multiplies every alternative at the same
  stop by the same phase. This freedom survives all four measurements.

The signs describe whether activating a contact raises or lowers the
energy relative to parking the same lower. They do not give negative
particle masses. The [absolute comparison](sharp_return.md#what-remains-unmeasured)
still needs a reference beyond a rearrangement of the same charges.
The cost is per local write. A [guide frequency](mass_table.md) is
per sweep of two writes.

Run from the repository root with
`.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference.wait_meter`.
