# Weighing both partners from the same birth

Observers **1557806850 and 1557806862** compare the stationary lines of the two singles produced at the rank-49 birth. On matched copies they place each partner on the same target ring and compare it with parking that partner on the other side of their connector. With the printed c4 electric action, the **charged line exceeds the neutral line by 0.2907544 to 0.2982457 exchange-action units** after subtraction of the separately measured connector works. The interval has joint 99% coverage under the independent simulated-copy model. The exact neutral line is 16. The charged spectral calculation gives an excess between 0.29445653 and 0.29445654. [Detector counts and field words](companion.json) · [Charged spectral and clock calibrations](parking.py)

## Bringing the neutral partner to the same reader

A fresh Collider replica uses release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The herald selects a charged lower at 1557806150 and a neutral upper at 1557806151. The native loader puts the lower at target owner 1557806850 and the upper at reference owner 1557806863. The four exchanges below keep the same two singles and three colour compensators. Every signed full-exchange amplitude is +1. Both endpoints read opposite fluxes on each exchange and each of the 32 owners recovers its stock charge from its incident field. The 36-seam electric word starts with the measured birth dressing. [Native preparation and custody](NATIVE.md) · [Pinned Collider replay and package generator](companion.py)

| Exchange, ordered from left to right | Incoming stocks | Outward flux in thirds | Electric work, c4 |
| --- | --- | ---: | ---: |
| 1557806863 to 1557806862 | Upper, vacant | 0 to 0 | 0 |
| 1557806850 to 1557806862 | Lower, upper | −3 to 0 | −1/4 |
| 1557806862 to 1557806863 | Lower, vacant | 0 to 3 | +1/4 |
| 1557806863 to 1557806861 | Lower, vacant | 0 to 3 | +1/4 |

The lower stays parked at 1557806861 in both neutral arms. The setup costs 1/4 c4 unit before the clocked comparison. Moving the upper between the target and the reserve, or around the entire target ring, leaves every electric reading intact. Its ten positions have ten distinct local stock words and one shared field word. The upper returns to the complete initial word after one circuit. A charged circuit on the same ten sites changes the field winding. This gives the two partners different motion even though both trigger the load-one detector. [Complete routed words](companion.json) · [Charged winding check](test_parking.py)

## Stationary neutral fringe

The ring uses all ten adjacent exchange projectors with unit gain and the squared load difference with gain \(g=8\). The connector, exterior transport and field stepping are parked during the dwell. Exactly two bonds join the upper to a vacancy at each position. On the ten position records the relative generator is \(2gI+I-(T+T^{-1})/2\), where \(T\) shifts the upper one site clockwise. The reserve sees ten vacant target sites. The identical electric diagonal on the two arms cancels. The all-positive, equal-amplitude ring preparation has stationary line \(2g\). Giving successive sites opposite phase changes the line to \(2g+2\). Both preparations have identical stock and field probabilities before the dwell. At one clock unit the alternate phase changes the X-plus probability from 0.0211703 to 0.8301584. [Full-matrix and phase control](test_companion.py)

A coherent connector pulse divides the upper between the active ring and the reserve. Nine calibrated rotations distribute the active amplitude. At the \(j\)th bond, counting from zero, the rotation retains fraction \(1/(10-j)\) of the entering probability and passes the rest one site clockwise. Each rotation uses the partial exchange \(e^{-i\alpha(I-S)}\) with \(\cos^2\alpha=1/(10-j)\). The right-site occupation receives phase \(i\) before the exchange and \(-i\) after it. An occupied pair receives a common \(e^{i\alpha}\) correction on its one-upper subspace. This realizes a real rotation and fixes a vacant pair. The inverse sequence brings the upper back to the connector. The independent test checks the full operation on all ten positions and the reserve. The full exchanges and field words are Collider readings. The coherent partial pulses, occupation phases, isolated exposures and signed terminal readout are commissioned apparatus. [Pulse data](companion.json) · [Operation on the reserve and ring](test_companion.py)

For dwell \(t\) on the shared dimer calibration, the neutral signed means are \(X=\cos(16t)\) and \(Y=-\sin(16t)\). A sign has probabilities \((1\pm X)/2\) or \((1\pm Y)/2\). The ideal outside probability is zero. The charged reader retains its outside counts and all wound returns. Both experiments use fresh independent copies for each sign, fifteen doubling dwells from 1/16 through 1024, and a held exposure of 2/5. The phase decoder uses the prior interval [0, 36] and the ground-overlap certificate before reading the held copies. Without that band, adding \(32\pi\) to a line gives exactly the same fifteen dyadic phases. On the neutral held setting the ten million X trials gave 9,965,808 plus and 34,192 minus. The Y trials gave 4,418,088 plus and 5,581,912 minus. No held neutral trial gave an outside reading. [Outcome laws, counts, held forecasts and seed](companion.json)

## Clock and connector subtraction

The separate count bank covers 64 signed Ramsey means, eight field-only signs and one shared clock. At exposures of one and two, the operators hold stock motion and apply only the c4 electric phase. They read X and Y in each partner's connector experiment. The dimer comparison uses its calibrated first rising half-turn and gives 91,926,187 transfers on 400 million simulated copies. The first-branch inversion recovers [0.9996996, 1.0001417] exchange-action time units per sixteen local bookings. Equal calibrated exposure and the shared dimer are premises of the comparison. [Clock and field instrument](parking.py) · [Independent count reduction](test_companion.py)

| Quantity read at the connector | Charged lower | Neutral upper |
| --- | ---: | ---: |
| Raw stationary line | [16.5411326, 16.5501454] | [15.9968844, 16.0056566] |
| Field-only work | [0.2488125, 0.2509042] | [−0.0010020, 0.0009798] |

The count model assigns failure probability 0.008 to the 72 signed comparisons collectively and 0.002 to the independent clock. A two-sided Hoeffding bound and the numerical allowance give an absolute error below 0.001401 per signed mean. For each sharp field reading, the distance from the observed phase vector to the true unit vector is at most \(\sqrt{2}\) times that error. Intersecting both dwell intervals measures the connector work with either sign allowed. The reducer subtracts the two raw frequencies and their field-work difference on the common nominal clock, then divides the result by the dimer interval once. The result resolves a finite excess for the charged guide. Its charged winding field contributes to that excess. The fixed spectator contributes a common energy within each experiment. [Statistical model and reduction](companion.py) · [Independent checks](test_companion.py)

The energy reference for each partner is the same partner in the reserve. Its intrinsic rest energy can take any value in this comparison. Both partners incur the same two load-contact costs of 8 inside the target, so their difference cancels that contribution. Adding a constant energy per weak constituent multiplies all arms by the same phase. The measured excess distinguishes their stationary insertions in this ring. A physical electron rest energy also requires a mapping from these confined modes, the clock and the energy scale to laboratory observables. [Energy-origin control](NATIVE.md)

## Current after equal phase kicks

The ten target owners can also compare the partners without an energy or length conversion. They prepare the neutral upper in its uniform mode and select the charged lower with the supplied lowest-line filter on the c4 winding release. Its partner stays parked outside the target on each copy. An added bank of local phase plates multiplies the target's occupied load-one stock at site \(r\) by \(\exp(iqr)\), with \(q=2\pi k/10\). Each plate fixes vacancy and acts identically on the upper and lower. The plates preserve the stock and electric words. On a charged word \(n=10w+r\), integer \(k\) gives \(\exp(iqr)=\exp(iqn)\) even across the closing bond. The common phases, their orientation and their transfer to both stocks are apparatus settings. The native birth replay authenticates the substrates. [Phase protocol and counters](companion.py) · [Charged ground preparation](INERTIA.md)

Immediately after the plates, a fair choice activates one of the two matchings of disjoint target bonds. The occupied bond records its address and its signed imaginary exchange quadrature. Its two outcomes coherently compare the full alternatives related by a dressed swap, including the electric write on a charged hop. A sharp field read before this comparison destroys that coherence. If \(a,b\) are amplitudes on an oriented pair, the joint address and sign probabilities contributed by that pair are \(|a\mp ib|^2/4\). The divisor includes the random matching. The receivers sum over the orthogonal electric words for each bond. Every admitted single gives exactly one signed reading. Both species use the same matching, sign and hopping gain \(J\). [Independent full-bond projectors](test_companion.py)

The mean multiplied by \(J\) is the oriented current. For the charged ground with real amplitudes \(g_n\) it is \(J\sin(q)\sum_n g_ng_{n+1}\). For the uniform neutral input it is \(J\sin(q)\). The neutral mode has a constant site distribution after the kick and carries circulation around the ring. Its finite signed bond current is the quantity compared here. Alternating the neutral launch phases reverses that current at the same kick and preserves all ten initial site probabilities. [Current and phase controls](test_companion.py)

For each partner the owners take half the difference between the currents at kicks \(+1\) and \(-1\). With 16,777,216 fresh simulated copies per setting, the **charged-to-neutral current ratio is 0.8784086–0.8844106**. Its reciprocal, **1.1306965–1.1384223**, measures the neutral-to-charged current ratio directly. The calculated values are 0.8817057660 and 1.1341652040. The hop and action units cancel under the common-gain premise. The reciprocal is also the numerical impulse mass of this charged ground in hopping units. The finite neutral comparison alone determines neither a continuous neutral response at zero momentum nor either partner's rest mass. [Signed address counts](companion.json)

| Partner | Predicted magnitude at the held kick pair ±2 | Measured antisymmetric magnitude |
| --- | ---: | ---: |
| Charged lower | [0.8370376, 0.8400728] | [0.8375224, 0.8393981] |
| Neutral upper | [0.9498673, 0.9529023] | [0.9501547, 0.9520304] |

The forecasts multiply the measured bin-one magnitudes by \(\sin(2\pi/5)/\sin(\pi/5)\). They use no held counts. Eight independent sign settings share a two-sided Hoeffding budget of 0.01 for this recoil comparison. The error allowance includes the rounded multinomial laws and the charged ground certificate. Every simulated trial begins on an admitted ground copy. The separate 99% stationary-line panel has its own counters and confidence budget. [Detector laws and sampling seed](companion.json) · [Independent count reduction](test_companion.py)

Run from the repository root with the pinned Collider checkout.

```sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.electron_weighing.companion --collider /path/to/large-defect-collider --verify
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/electron_weighing/test_companion.py
```
