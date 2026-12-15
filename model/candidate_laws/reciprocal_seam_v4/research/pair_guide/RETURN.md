# Which prices can a coherent reversal distinguish?

**At zero battery drop either receiver can change the return
frequency by about .0405622 phase units.** The extra frequency
when both contacts run agrees with the sum of those two changes.
An additional price paid only when both switches are on would
violate this test.

Use the [coupled source](SOURCE.md) at count eleven with zero
battery drop. In this experiment C retains coherence between
unspent and emitted alternatives. Neither receiver reads the
emission flag. On fresh copies recombine the equal modes at
the near contacts. During a further matched delay choose
independently whether the left and right exchanges run. Keep
the electric terms on. Reopen the source comparison and
report each of the two signs or the refusal to recombine.
Use both quadratures.

## Four frequencies

Let F₀₀,F₁₀,F₀₁,F₁₁ be the slow lines with the indicated
contacts active. Write B = F₀₀, L = F₁₀−B, R = F₀₁−B and
J = F₁₁−F₁₀−F₀₁+B. The [prediction](return_plan.py) uses the
battery balance for B and the two separate receiver delays
for L and R. It predicts J = 0. No interference counts enter.

| Source control | B | L | R | J |
| --- | ---: | ---: | ---: | ---: |
| Ordinary | 0 | .040562200 | .040562200 | 0 |
| Extra 1/108 per created stock | .018518519 | .040562200 | .040562200 | 0 |
| Permanent term proportional to charge | 0 | .040562200 | .040562200 | 0 |
| Opposite shifts on active contacts | 0 | .049821460 | .031302941 | 0 |
| Extra 1/108 only on joint exposure | 0 | .040562200 | .040562200 | .009259259 |

Allow 8 × 10⁻⁹ on each displayed entry. On the ordinary source
J lies between −6.61 × 10⁻⁹ and 6.80 × 10⁻⁹. These are simulated
phase differences per matched count, conditional on stable
references and the specified delay controls.

## Read the source sign

An unspent alternative has both recombined near contacts empty.
On emission each has exactly one stock. Only the component with
both stocks at home can interfere with the unspent alternative.
Apply the insertion map to the unspent amplitude to express it
in the same basis as the emitted return. Call these two home
components x and y, including their unobserved occupations.
For phase s = 1 or i the two sign probabilities are

    ‖x ± s y‖²/2.

All other outcomes give the refusal. On a held contact the
electric price relative to the empty tip is zero at home and
there is no hop into home. On an active contact there are
two lines m and h. Thus the cross term on settings a,b has
a slow frequency B+a m_left+b m_right on the ordinary family.
It can also include higher frequencies with at least one h.
The coincident activation control adds ab/108. A permanent
price per created stock contributes twice that price to B.
The disconnected guides have identical spectator evolution
in both alternatives by the [source reduction](SOURCE.md).

Use the [integer delay bank](READINGS.md) with 96 fair choices.
The higher frequencies are in (π/2,3π/2) for the stated
settings. The binomial multiplier suppresses each by at least
a factor 2⁴⁸. The low contribution must have resolved contrast
and a unique winding. Both tests are applied separately to
every setting. The [replay](return_line.py) operates the full
occupied contacts. An [independent calculation](test_source.py)
reconstructs the first joint bank directly from the five
source amplitudes.

Draw 2²⁷ independent trials per quadrature, setting and delay.
For the 1,080 marginal probabilities allow
√(log(2·1080/.01)/(2·2²⁷))+10⁻⁷. The margin covers suppression
and numerical errors in this replay. Propagate both endpoints
of each interval through every signed combination. Add the
.01 family risk to those of the independent predictions.

## What stays tied?

A permanent contribution proportional to charge vanishes
on this neutral history even with one exchange held.
Conversely a relative phase rate (a−b)/108 on the emitted
alternative changes L and R oppositely. The joint return is
unchanged. Putting the same accumulated phase in the analyser
instead reproduces every sign and refusal rate to within
10⁻¹⁰ in the replay. A permanent copy of the battery choice
destroys both quadratures. Therefore the four comparisons
identify the separate exposure costs relative to the declared
phase reference. They cannot establish an absolute charge-odd
energy or distinguish it from an uncalibrated reference drift.
