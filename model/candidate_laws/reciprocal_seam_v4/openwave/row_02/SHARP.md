# Can an ordinary sharp release measure the stationary recoil?

**Both first responses can be recovered without preparing either stationary
mode.** On the first catalogue triple the inferred even response lies in
.95970–.95982 and the odd one in .78039–.78047. The two signed
contributions to the raw first response are about −.080343 and +.080343.
Pooling the neutral orders loses this contrast. Their separate readings
recover the results of the [stationary launches](RECOIL.md) on all twelve
panels. No absolute energy enters the inversion.

[Sharp replay](sharp.py) · [Terminal counts](sharp.json) · [Independent check](test_sharp.py) · [Panel identification](../rest_reference/discrimination.md)

## Inputs

Use the [same Level 202 bookings](RECOIL.md#which-records-are-shared),
manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
A = 1442341204, H = 1442341236 and B = 1442341207 on panel 00.
The receipt names the other representative addresses and footprints.
Start with the sharp lower, upper and vacancy in their recorded order.
Use the prescribed two electric references on fresh copies. No pulse
or sign comparison below was read from the archive.

At each stop record the lower position. For that position compare the
symmetric and antisymmetric signs of the other two slots. A and its
neighbours can bring those slots together by full exchanges with the
electric writes. Restore the route on the way out. Each comparison
requires an order analyser that preserves the neutral coherence. All six
terminal bins count. Use the independent [sweep spectra](../rest_reference/beat.json)
on their calibrated branch. The inversion receives frequencies, signs,
initial position and terminal counts. It uses no stationary eigenvectors.

## Recover the weights of the sharp start

In either sector label the three modes in order of increasing phase.
Let aᵢ be the squared projection of the initial lower position onto
mode i within that sector. A sharp ordering gives each sector weight
one half. For dᵢⱼ = phase j minus phase i, the joint probability of this
sign and a return to the initial lower position after m sweeps is

    1/2 + Σᵢ<ⱼ aᵢ aⱼ (cos(m dᵢⱼ) − 1).

This is half the squared modulus of the return amplitude. Fit the three
products Pᵢⱼ from m = 1 through 6. Use a₀ = √(P₀₁ P₀₂ / P₁₂).
Rotate the indices for the other two weights. Reject unresolved
products and inconsistent normalization.

## A finite wait removes the unwanted coherences

For each of the six gaps d, choose m = ceil(π/(2d)). Independently
draw a delay of 0, m or 2m sweeps with weights proportional to
1, −2 cos(md), 1. They are nonnegative in this range. Their normalized
Fourier coefficient at d vanishes since

    1 − 2 cos(md) exp(i md) + exp(2i md) = 0.

Wait for the sum of those delays before the electric pulse. Align
the local counts, including every idle visit. The sum takes at most
24 sweeps. Averaging the probabilities multiplies the six Fourier
coefficients. In each sector every off-diagonal mode term vanishes
on this calibration. No observation of which mode occurred is needed.
The terminal signs and the pulse respect the order sectors, so coherences
between sectors cannot affect these probabilities.

## Reconstruct the response

Use the four [electric impulses](RECOIL.md#impulse-and-return) and
measure after one, two or three further sweeps. Give the other sign
score zero. Applying the same displacement formula to this bank gives

    G(n) = Σᵢ<ⱼ (aᵢ−aⱼ) |Xᵢⱼ|² sin(n dᵢⱼ).

The factor two in the pure-mode response cancels the half from
the sharp order. Solve for the three sine coefficients bᵢⱼ.
The reconstructed first response of the lowest mode is

    2 Σⱼ>0 sin(d₀ⱼ) b₀ⱼ / (a₀−aⱼ).

Reject rank loss or a denominator interval containing zero. Including
both signs in one detector can introduce exact frequency coincidences.
Keeping them separate gives full column rank in both inversions for
each panel. This measures a response of a specified spectral component.
A particular launch is never assigned a hidden mode.

## Error budget

For each of 432 scored means the radius is
r = √(2 log(1024/.01)/2⁴⁶) + 10⁻⁹. This covers the simulated
counts jointly at 99% or better, including rounding the sampling
probabilities to ten decimal places and balancing the largest bin.
The [spectral checks](../rest_reference/beat_test.py) bound each
gap error by F = 2.1 × 10⁻¹⁰. In a return row allow r + 6F because
the products sum to at most one. In an impulse row allow

    (1+√2) r + 6 × 24 F + 9 F.

The wait transform changes by at most 24F. Within one sector there
are six ordered off-diagonal terms, each with initial coefficient
of magnitude at most 1/2. The response operator has norm at most
2 since the pulse and readout positions have norm one. The final
9F bounds the changes in three sines with at most three sweeps.
Multiply each error by the absolute row sum of the left inverse,
check its product with the design matrix and allow 10⁻¹⁰ extra for
numerical inversion. Evaluate positive products and signed ratios
at their interval endpoints. The numerical margins are checks on
this finite replay. There is no assumption of this precision for
a laboratory apparatus.
