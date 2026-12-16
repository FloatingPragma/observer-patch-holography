# Calibrate the kick by leaving one electric reading unread

**2a · A variance comparison can replace controlled operation order.**
On four Q preparations it predicts the middle detector's extra
variance to be 1, ½ or 0 according to how the same two electric links
are measured. An unobserved phase in the meter can conceal a factor of
two in the applied pulse strength without changing its displayed resolution.

[Exact replay and controls](test_q_meter.py) · [Signed pulses and addresses](q_strip.py)
· [Relative kinetic test](../row_27/q_reciprocal.md) · [Field calibration](q_action.md)

## Same charge sector, fresh copies

Use the [Q follow-up](q_release.md) on Level 202 r3000, release
`20261203-electric-seams-v1`, shot 0, seed 2026120202, manifest
SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
Hold the charges fixed after each sharp word AD, AC, BD, BC.
Prepare quantized field copies with the corresponding first-write
means. The incident covariance can differ by word. For each comparison
repeat the same preparation, with finite second moments.

After record 1 insert a supplied nondemolition electric meter on
X = Q (7412→7456) or AB (7764→7784). Add 1597170000 to addresses.
Keep every trial, ignoring the pointer outcome. At the next continuing
field write compare the covariance of commuting electric answers at
7413→7458, 7414→7415 and 7765→7786 against an unmetered copy.
Call these outputs Q rim, M rim and BK rim. Require calibrated electric
gains in thirds on both sides, stable noise and unchanged scheduling.
Independently test the scales by known electric turns at the readouts.

The real Gaussian instrument with reading y has multiplier

    M_y(X) = (2πσ²)^(−1/4) exp[−(y−X)²/(4σ²)].

Two independent readings in succession with no evolution have difference
variance 2σ². The instrument commutes with Gauss constraints. Integrating
M_y(x) M_y(x′) gives exp[−(x−x′)²/(8σ²)], exactly the channel of phases
exp(−isX) with s Gaussian of variance 1/(4σ²). If a unit phase shifts
the output vector by c in the linear field map, the covariance change is

    ΔΣ = c cᵀ/(4σ²).

This holds for any incident field law in the stated domain. Applying
the two opposite phase signs on fresh copies gives half their mean
difference s c. Thus |cᵢ|=2σ√ΔΣᵢᵢ and s is recovered without a
winding convention once the orientation is fixed. Counting the electric
pulse and the unit turn in a common physical time is unnecessary.

## Infer the two columns and reserve a third experiment

With σ=3 the Q meter adds variances (1,¼,0) and the AB meter (0,¼,1).
Each adjacent covariance change is −½ on its responding pair. This fixes
c_Q=(6,−3,0), c_AB=(0,−3,6) taking the two outer self responses positive
by orientation and the positive diagonal kinetic hypothesis.
With this normalization the measured magnitudes are reciprocal kinetic
coefficients. They give K_Q=K_BK=1/6, K_M=1/3 and the separate signed
half responses (1,−½,0) and (0,−½,1) both give s=1/6.

| Held instrument | Extra M variance | Extra Q-rim to BK-rim covariance |
|---|---:|---:|
| One pointer on Q + AB | 1 | 1 |
| Two independent pointers | ½ | 0 |
| One pointer on Q − AB | 0 | −1 |

A sum or difference pointer must couple coherently to both links.
Adding two displayed numbers after separate readings gives the middle
row. Doubling σ divides all changes by four. The unused 7409→7420
output has zero extra variance. With absolute errors .001 each in σ,
variance differences and signed half responses around the nominal
values, the two outer K lie in (.16652,.16681), the middle K in
(.33255,.33412) and s from either outer answer in (.16636,.16698).
These are design tolerances on moments, with no shot-count claim.

## What the displayed width misses

Multiply M_y by exp[ib(y−X)²/(4σ²)]. All pointer probabilities and the
width check survive, while the random phase variance acquires factor
1+b². Halve κ in the [c4 bracket](../../../reciprocal_seam/SPEC.md#declared-construction),
double the actual applied phases and take b=√3. Both the signed half
responses and all the above covariance changes survive, including the
held and width controls. This counterfactual concerns these contrasts,
not every c4 comparison. More generally for a translation-covariant
pointer with the same Gaussian modulus, the unread phase distribution
is the squared Fourier modulus of the pointer wave. Its variance is
1/(4σ²) plus the variance of the derivative of its phase, by Parseval
for finite derivative norm. Thus the displayed width alone gives an
upper bound on |cᵢ| in this class.

The simulated calibration requires the real, minimum-disturbance
instrument or independent characterization of its back action.
Neither a native unbiased pointer nor a physical clock or bulk area
is derived. A separate controlled order with a known unit turn tests
the phase scale by another route.

From RER run `python -m pytest -q model/candidate_laws/reciprocal_seam_v4/openwave/row_26/test_q_meter.py`.
