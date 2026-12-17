# What changes when a charge takes the trip?

**Both receivers recover the predicted variance ratio from
two charge paths at their own contact.** The extra payment
for a changed electric preparation follows the screen
projection instead. The second delayed report also
distinguishes a new route for a signal from a static
extension of the same readings.

[Experiment and hypothesis class](README.md) ·
[Charge calculation](contact.py) · [Sampling](trials.py) ·
[Propagation control](propagation.py)

## A local interference measurement

Use the [same two Level 4 bookings](README.md#what-the-two-observers-compare).
Put the lower at 1207 and the dual at 1197. Prepare the
minimum electric mean for those charges and zero mean raw
flux, with the matched c5 fluctuations. The minimum lies
in the kernel of Bᵀ and stays fixed. Use independent copies
at each appointment. As in the [joint action](../../../../openwave/joint_field/ACTION.md)
take a full exchange to translate between the two electric
sectors while fixing the raw flux, with no extra phase.

Prepare two coherent paths of equal weight. On one leave
both charges at home. On the other take the local charge
out by one full exchange, apply the electric factor and
bring it home by the inverse exchange. Apply the common
flux factor on both paths. Do this at count zero alone,
then on separate releases at counts zero and two or zero
and three. Keep all other exchange disabled. Read the
two signs of the path interference in separate real and
imaginary settings. The coherent control and reversal
are supplied. A store which leaves distinguishable bills
would alter the interference. This experiment assumes a
drive without such a record and makes no inference of a
net energy payment by the drive.

Let j = ±3 be the signed write in the link orientation
and let μ be the incident mean read on that link. In the
interaction picture each excursion applies

    exp[−iχ(j² + 2jμ)] exp[−iη Xₙ],    η = 2χj,

where Xₙ is the centred electric quadrature of the free
field at that visit. This follows by translating the
electric square and undoing the translation. A sign reversal
of j changes the linear phase. The modulus of the vacuum
expectation for one excursion is exp(−η² Vᵤ/2). At two
visits separated by n the two displacements add. Their
commutator is scalar, so the modulus is

    exp[−η² Var(X₀ + Xₙ)/2].

The c5 creation coefficients rotate by exp(iθ) at each
visit. Thus their squared magnitudes weight the cosine of
nθ for the symmetric covariance. Their imaginary product
gives the extra phase η²(xₙ₋₁−xₙ)/(4χ) because each
mode contributes 2 tan(θ/2) sin(nθ) to the difference.
For n = 2, X₀ + X₂ is twice the v combination at count
one by the free recurrence. Stationarity gives

    log |visibility at 0 and 2| / (4 log |visibility at 0|) = Vᵥ/Vᵤ.

The predicted complex interference uses local mean
responses and the calibrated incident mean. A direct
ordered product of oscillator displacements agrees within
4 × 10⁻¹² for all six comparisons, including the reserved
zero and three check. The latter real readings are .994427
and .994477, and the imaginary readings −.056550 and
−.059274. These are replay differences on known model
inputs. The lagged bounds in the [derivation](README.md#prediction-from-just-the-local-return)
control the finite-window prediction before comparing.

## Resolution of the two ratios

The [sampling calculation](trials.py) generates sufficient
statistics of independent ideal trials, seed 12071197.
It assumes matched releases, calibrated signs and no drift.
Every stop uses fresh Gaussian on/off pairs. Their normalized
difference has variance 2Vᵤ/9. Across stops allocate
2³⁶ pairs per receiver in proportion to the largest
absolute filter coefficient, rounding up and keeping at
least one pair per stop. Each of the six linear estimates
per receiver has the resulting normal error with Vᵤ bounded
by √2/(4χ) from the frequency certificate. Add the window
bounds before taking ratios.

Use 2³⁴ binary trials per interference quadrature. Compute
two-sided exact binomial intervals, take the nearest and
farthest radii of the resulting rectangle, then bound the
log ratio. Set the error probability of each of the twelve
response estimates and twelve quadratures to .01/24. A
union bound gives simultaneous coverage of at least 99%
under these assumptions. The count budgets specify simulated
precision. They do not establish feasibility in a laboratory.

| Receiver | Screen only | Line | Higher upper limit | From charge |
| --- | ---: | ---: | ---: | ---: |
| 1207 | .43582–.43702 | .39478–.39749 | .38986 | .39582–.39644 |
| 1197 | .42682–.42803 | .39243–.39514 | .38854 | .39349–.39412 |

The intervals include sampling and truncation. Unknown
occupation, gain drift or which-path records require
separate controls. Multiplying both free shear sizes by
√5/2 at fixed bracket, with the same chart, routing and
field alphabet, changes the two ratios to .291087 and
.288400 with the correspondingly stationary preparation.
The changed return forecasts them using the new first
column and χ. The positive squared frequencies scale by
5/4, so the same gap bound holds and t stays positive.

## Which price does the charge pay?

Compare separate preparations with displacements ju and
jv and identical covariance. The latter adds a controlled
circulation −jBBᵀu/2, requiring another actuator. The
divergence is the same. From the minimum for the original
source the two new minima therefore cost the same extra
.00673478 at the lower and .00851567 at the dual. For
P the projection onto the range of B, the residual over
the new minimum is χj²‖Pu‖² or χj²‖Pv‖² by orthogonality.
This result follows independently from the
[potential calculation](../pair_source/FIELD.md).

At 1207 the two residuals are .0264710 and .0115533.
At 1197 they are .0260536 and .0111359. Their ratios
.436451 and .427423 are those of g₀ = 2P. The fluctuation
response g₁ cannot price these displacements by one
multiplicative conversion. Neither reading assigns the
rest energy of an isolated particle.

## Could a signal leave the observed sheet?

Consider any real self-adjoint step T′ on an enlarged
channel space with orthogonal, equally normalized electric
readouts, initial unit write u confined to the observed
sheet and vanishing incident flux difference. Require the
same two-step recurrence with

    E₀ = u,   E₁ = (2T′−I)u,   E₂ = 2T′E₁−u.

Let x₁ and x₂ be the local returns and v the observed
part of (u+E₁)/2. Then

    ‖T′u‖² = 1/2 + (x₁+x₂)/4,
    unobserved square = 1/2 + (x₁+x₂)/4 − ‖v‖².

The identity follows by expanding the recurrence and
moving one factor T′ across the inner product. Using any
subset of the reported components gives an upper bound.
On both links the two incident faces give
u · BBᵀu = 2/9 and ‖BBᵀu‖² = 14/81 by direct rational
sums. Thus x₁ = 7/9 and x₂ = 41/81. Eleven reports
already account for the entire square 133/162. Under these
hypotheses no component of T′u can leave that set.
Allowing .001 absolute uncertainty on each of the normalized
first and second reports raises the upper limit to .001942.
This is a resolution requirement separate from the sampled
local ratios.

For the comparison take seven periodic layers, far enough
that two visits cannot circle them. Replace B by B tensored
with D = cos(π/12) I − sin(π/12) shift and use its transpose
in the other shear. Divergence is still conserved on each
sheet. The diagonal of DDᵀ is one, its two neighbouring
entries are −1/4, and its largest eigenvalue is at most 3/2.
The new squared frequencies are at most two. The entire
first column on the observed sheet stays fixed. The outside
square is 7/1296 and the second local return rises to
19/36, confirmed by direct propagation.

The exclusion concerns these two writes and this class of
reciprocal propagation. It permits a static depth, a different
observer correspondence, hidden channels first excited
later and equations with memory. Recovering a physical
three-dimensional ruler or a coupling to gravity needs
additional evidence.
