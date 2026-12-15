# How do the wave and transit readings fix a price?

## Which speed does the colour tag measure?

On a separate preparation put colour 2 at A₀ in a ring of
colour 1. Each pair of colours has equal charge. Swapping them
preserves the electric readings. Use the signed exchange
coefficient −g on Aⱼ,Bⱼ and +g on Bⱼ,Aⱼ₊₁. Each site has
zero diagonal sum. This is a declared signed comparison
on the same sequence of contacts. Supplying the sign and
simultaneous action requires more than the positive,
scheduled v4 release.

Let d count the shortest number of links to the reporting
detector. At count two give a binary mark with probability
d²/256. With 32 links the product of the hopping signs is
positive, so rephasing the sites makes all hoppings equal.
The spatial distribution is unchanged.

On the infinite path with bilateral shift T, generator
g(T+T†) and range operator X, the velocity i[H,X] commutes
with H. The second moment from a sharp origin equals 2g²t²
because the velocity maps that input to two orthogonal
neighbours with modulus g. The finite propagator is the
periodic sum of the infinite one. At distance k ≥ 16,
expanding the two commuting shifts bounds the amplitude
by 2ᵏ exp(4/(k+1))/k! at t = 2 and 0 < g ≤ 1.
The sum of absolute amplitudes on both tails is at most

    b = 2 · 2¹⁶ exp(4/17) / (16! (1−2/17)).

Keep |k| < 16 separately. Folding the tails changes the
truncated moment by at most 256(2+b)b by Cauchy–Schwarz.
The infinite discarded moment is at most 512b² by summing
the geometric bound with ratio 2/17 and the k² weight.
Together these cost less than 10⁻⁵. Thus the measured
moment estimates 8g² with the stated error. In A spacings
the neutral root mean square distance per count is g/√2.
The coefficient g is the small-angle neutral dispersion
slope. Neither quantity is a universal limiting speed.

## Which wavelength enters?

On the charged preparation start with one addition on A,
split uniformly by four balanced stages. Apply the phase
increment q on adjacent outputs. Measure the sum ports on
disjoint even and odd neighbours with phase 1 or −i
on the odd arm. A is otherwise empty. Summing over the
pairs and all seats gives (1+cos q)/2 and (1+sin q)/2.
The reader compares both frequencies with every sixteenth
root of unity. Only one root may survive. The pure periodic
launch and common phase convention are preparation assumptions.
A sufficiently close mixture can pass this finite test.
The training phase π/4 spans eight A spacings per cycle.

## Why measure both quadratures?

Use the [occupied signs](../port_crossings/TREE.md) and
[compensated tip](../active_recoil/SUPPLY.md). Change the
comparison sign on the B tips. The local blocks become M
and −M. In position space Bⱼ receives g times the difference
of Aⱼ and Aⱼ₊₁. On a contact line z and the measured wave,
write D = 1−exp(iq). The two-bank generator and response to
an A input are

    H = [[z, g D*], [g D, −z]],      E² = z²+g²|D|²,
    a = cos(Et)−i z S,   b = −i g D S,   S = sin(Et)/E.

The [replay](circuit.py) propagates the full 768-seat
generator in position space. A spatial Fourier combiner
collects the measured wave at each output. This operation
on all A and B contacts is supplied. No energy projection
or inferred frequency enters the propagation.

On separate copies read one random B seat and the differences
between sum and difference occupations at a uniformly chosen
matched seat. Use b with phase 1 or i. Map a zero difference
to a fair binary result. Subtract the matching blank rates and
multiply by 24. This gives B = |b|² and the real and imaginary
parts of C = a b*. The B columns can move during the exposure.
Their one-body contribution cancels because both preparations
use the same propagation. The [scalar identity](Reading.lean)
gives

    D C = g |D|² S (z S + i cos(Et)),     z/g = Re(D C)/B.

Reject B compatible with zero. Use all combinations of the
endpoints for the numerator and denominator. For the forecast
replace g and z by their interval centres. With half-widths
dg and dz, the generator error has norm at most
√(dz²+|D|²dg²). Integrating the difference of the propagators
costs t times this norm. For normalized states this bounds
the trace distance and hence each output difference, since
each of the three Hermitian observables has spectral width
one. The localized forecast uses the uniform bound |D| ≤ 2.
The linear control changes |D| to |q| with the same phase.
This control concerns that specific dispersion at the
tested finite angles.

## How precise are the records?

For the [fixed sampling plan](plan.py) take 2³² independent
synthetic draws per marginal. Use ε = √(log(8192/.01)/(2 · 2³²))
plus 10⁻⁸. A union bound at risk .01 covers up to 4096
marginals, including the blank and both sides. A difference
has radius 48ε + 10⁻⁶ after rescaling. Apply the same rule
as separate families to the filled preparation and the supply
tests. The independent angular and detector experiments
give their own counts. Calibration and family risks add.

The [junction bound](../port_crossings/METER.md) gives
unwanted input weight below 7 × 10⁻¹² before the sum
selection, whose acceptance exceeds .999. The spatial and
wave sensors sum over all angular channels. Their cross terms
vanish by orthogonality. Their error from this weight is below
10⁻⁶ including the numerical allowance. The [arrival](ARRIVAL.md)
experiment resolves individual bearings and uses an amplitude
bound instead. All trial counts specify simulated precision
conditional on preparation. They imply no apparatus throughput.
