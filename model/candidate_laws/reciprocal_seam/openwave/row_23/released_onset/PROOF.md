# From released charge and field readings to the two comparisons

## Which operation could move a charge?

The [strict column](../../../electric.py) sends double and vacancy
to the two single words (4,5) and (5,4), with opposite amplitudes on
each of two coin results. Flip the basis sign of one word. The two
amplitudes are now equal. The [quiet identity](../../row_04/WeakRelease.lean)
and [direct test](controls.py) cover either single against every possible
stock. No primary service can move the lower afterwards. In a basis
labelled by the addresses the [free field](../../../SPEC.md#electric-seams)
acts as a unitary in each address sector. Each sector norm is preserved.
Any incoming field displacement or diagonal voltage also acts within
sectors. Induction therefore gives the same probabilities for every finite
composition. This holds with arbitrary unread spectators. A booked swap
changes sectors, and an intact pair that is actively exchanged has
different dynamics.

In the [registered inverse](../pair_response/README.md) the blank is
exchanged with the symmetric combination of the two dressed words. The
antisymmetric combination is unchanged. Write z for the overlap of the
moved history against the unchanged one, after undoing the link shift
in the comparison. Multiplying the moved arm by u of unit modulus gives

    P(blank) = (1 + Re(u z))/2
    P(moved) = P(unchanged) = (1 − Re(u z))/4.

Thus the opposite quarter turns give the blank contrast K = −Im z.
The +i moved probability equals (1−K)/4. The phase setting commutes
with all unbooked evolution and may instead be placed in the receiver.
A mark at formation makes z zero in the unread comparison. The changed
moved probability after the terminal return is a detector reading. It
does not imply that the lower moved during the wait.

## Prediction without the terminal data

Use the [Weyl reduction](../delayed_contact/PROOF.md) including spectators.
Let q=3 be the common change in thirds, θ the isolated phase of the first
record at 1. The other first records check that conversion. For optical
line j, let r be its normalized signed seam vector restricted to the three
contacts. From three free amplitudes a,b,c obtain cos φ = (a+c)/(2b).
Form the matrices

    L = θ(I − Σ r rᵀ),       Gⱼ = θ r rᵀ / sin φⱼ.

L is the static projection, including the action conversion. Gⱼ is the
Gram matrix of the displacement amplitudes on line j. For charge bits
b let F(n)=nL+Σ Gⱼ sin(nφⱼ). Relative to the blank, the phase accumulated
by b is −bᵀF(n)b. After removing the original seam displacement its
radiative displacement in each mode is multiplied by exp(−inφⱼ)−1.
For two histories differing only at receiver i, all products of the two
amplitudes at a given mode are real because the mode has one displacement
phase shared by all three launches. The extra imaginary overlap phase
therefore vanishes. With bᵢ=0 the result is

    zᵢ(n|b) = exp[−Σ Gⱼ,ᵢᵢ (1−cos(nφⱼ)) − i(Fᵢᵢ(n)+2(F(n)b)ᵢ)].

Averaging the four settings of the other bits is exact. Their final
address words are orthogonal. On a separate copy the other charge is
read directly. Conditioning is possible with a terminal measurement
because each word is conserved throughout the wait.

The [forecaster](prediction.py) reads only the initial isolations and
optical bank. The [producer](acquire.py) instead evolves all eight
coherent displacements by successive turns. A [second calculation](check.py)
advances real seam and face readings, sums their local phases, and uses
the positive square root of the radiation form to compute overlap loss.
The first two contrast calculations differ by less than 6.5 × 10⁻⁹,
including the 755 delays beyond the previous 270 observations. The
real-coordinate check agrees with the producer within 1.5 × 10⁻¹².
These are numerical consistency tests on shared calibration assumptions.

## Half response on one isolated charged pair

With other words unchanged the generating function of z factors into
independent Poisson weights of means gⱼ = Gⱼ,ᵢᵢ. A term of occupations
m contributes a sine of frequency ω = Lᵢᵢ + Σ mⱼφⱼ to K. Put G = Σgⱼ.
The sum with weight exp(−sn) at s>0 uses the geometric series

    H(s,ω) = sin ω / (2(cosh s − cos ω)).

Use the first term and all single optical quanta. Their sum is

    exp(−G) [H(s,λ) + Σ gⱼ H(s,λ+φⱼ)],   λ=Lᵢᵢ.

The remaining probability T=1−exp(−G)(1+G) contributes at most
T/(exp(s)−1) in absolute value and at most T/(4 sinh²(s/2)) to the
absolute derivative. These estimates include any aliases. All single
optical terms decrease because 0<λ+φⱼ<π. On 1/64 ≤ s ≤ .12, the
negative derivative from the first term alone has magnitude at least

    exp(−G) sin λ sinh(1/64) / (2(cosh(.12)−cos λ)²).

Subtracting the remaining derivative allowance leaves more than 2.86
on every contact. The half crossing is unique there. The reported
brackets compare the lower response to the upper half reference at
one end, then the upper response to the lower half reference at the
other. They use rounded optical inputs as calibrated, with no claim
of rigorous interval propagation for floating point or shot error.
At 1024 the omitted absolute tail is at most exp(−1025s)/(1−exp(−s)),
below 7.15 × 10⁻⁶ even at 1/64. The supplied clocks end at 1024.
The infinite sum is a convergence comparison for possible continuations.

## Response to the other charge

For sender a and receiver i, keep third word t fixed first. Write
w=Lᵢᵢ+2t Lᵢₖ, v=w+2Lᵢₐ. In the approximation that keeps just these two
static phases, the change in moved frequency sums to
(H(s,w)−H(s,v))/4. Its zero obeys

    cosh s = (sin w cos v − sin v cos w)/(sin w − sin v)
           = cos((v−w)/2) / cos((v+w)/2).

For the unread third pair, average both responses before finding the
root. For the full answer use both complex overlaps including radiation.
The [comparison](compare.py) brackets a reversal with the two indicated
probes. It makes no claim that the full transferred signal has only
one zero globally.

At any resolved delay n, the two histories give the phase ratio

    −arg(zᵢ(n|a=1)/zᵢ(n|a=0)) = 2Fᵢₐ(n) = (2θ/q) Σₘ₌₀ⁿ⁻¹ Eᵢᵃ(m)

on continuous lifting from zero. E is the signed change at i from the
sharp launch at a. The last equality follows by summing the linear
field recurrence. Each optical term contributes the sum of
cos((m+1/2)φ)/cos(φ/2), namely sin(nφ)/sin φ. The static part is constant.
The pulse is calibrated separately with no phase data. The per-step phase
difference has magnitude below π on the tested histories. Use signed sums
with magnitude at least .01 to bound division errors. A phase shift
common to both source branches and the visibility cancel exactly. This
gives a single conversion 2θ/q at **every** measured scale, despite the
reversal of the final signed rate. A calibrated time-dependent receiver
with fixed coupling reproduces these records.

[Lean](Release.lean) checks preservation through composition, the
two-port identity, the line half condition and difference, and the
division step. The Weyl reduction, calibrated optics and error estimates
are separate hypotheses and calculations. No hypothesis identifies
this response with a universal running charge.
