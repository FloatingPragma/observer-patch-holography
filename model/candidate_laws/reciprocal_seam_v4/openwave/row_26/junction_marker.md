# Two local counters measure the long-run contact cost

**One repeat frequency by count 26 determines the infinite sweep mean.** This works for any coherent superposition or mixture of six positions of one marked colour among five identical colours. Keeping the individual rates instead allows a signed calculation by count 14. Both horizons are shortest for the respective comparisons below.

[Experiment](junction_marker.py) · [Frequencies and settings](junction_marker.json) · [Exact checks](test_junction_marker.py) · [Six-holder calibration](junction.md) · [General receiver](junction_weights.json)

## 2a · Ask 290 or 483 one question

Use the Level 4 bridges on release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are simulated releases, with the [supplied exterior and fields](junction.py). In order 291, 290, 481, 483, 480, 482 give one holder colour 2 and the others colour 1. The marker can start coherently at several holders. Each holder counts its continuing records from A including waits.

| Count in each sweep | Contact IDs and pairs | Readers in order |
|---|---|---|
| A | 0 · 481–483 and 1 · 291–290 | 483, 290 |
| B | 2 · 483–480 and 3 · 290–481 | 483, 290 |
| C | 4 · 483–482 | 483 |

On each fresh copy draw a row `[count, id, weight]` of `tickets` with probability weight divided by `total`. The last two quantities use exact integer strings. Let the prefix run undisturbed. Only the selected reader tests its own colour just before and after that contact in one uniformly chosen [calibrated basis](live_source.md). Did the answer repeat? Include all attempts. If r is the pooled yes frequency, the long-run sum of active odd probabilities **per three-count sweep** is

    D∞ = 5(3−4r).

Each individual reading gives the pre-contact odd probability as 3−4r on its setting. The [registered generator](../../SPEC.md#the-local-comparison) therefore has long-run internal mean 40/108 + πD∞/6 radians per continuing count. The constant is the sum of the five field squares divided by 108. All electric waits are included. This is a time-averaged action response with the same phase of release. It excludes held exterior costs and supplies no absolute rest energy.

| Launch | First sweep sum | Pooled repeat | D∞ |
|---|---:|---:|---:|
| 291 | .750 | .719547 | .609053 |
| 290 | .750 | .703557 | .928865 |
| 481 | 1.125 | .699089 | 1.018225 |
| 483 | 1.125 | .692122 | 1.157554 |
| 480 | .750 | .717842 | .643151 |
| 482 | .500 | .717842 | .643151 |
| 291 + i 482 | .625 | .720076 | .598471 |
| 291 − i 482 | .625 | .717313 | .653733 |

The last two launches have equal amplitudes in modulus and agree on **all five** first-sweep repeat frequencies. An unread sharp location at launch would erase their difference. The pooled contrast exceeds .00276. With absolute repeat error ε the error in D∞ is at most 20ε. A total variation error δ in the lottery adds at most 5δ. On the exact schedule ε = .0001 suffices. These are required precisions. Raw simulation frequencies use units of 10⁻¹⁰.

## 1 and 2a · Why waiting finitely suffices

Pull each contact's odd projector back through every earlier free turn. Call the resulting effects Pₙ in contact order from n = 0. Sum each consecutive block of five as Dₖ. Each sweep shifts this sequence by conjugation with the same unitary U. For swap S the single pull of X is (X+SXS+i(XS−SX))/2. Thus 2¹²⁰ times the first 120 effects have Gaussian integer entries. The [tests](test_junction_marker.py) check all matrix entries on the six positions.

First form K = Σ wₖ Dₖ with w = `COMMON`/321489 from the replay. The 21 weights sum to one and shifting every term by one sweep leaves K exactly unchanged. Average this identity over shifts from 0 to L−1. Each shifted average of D differs from the unshifted one by at most 10k/L in operator norm since every sweep costs at most five. Hence the average converges to K. No eigenphase spacing or elapsed-time fit enters.

For a simple time-only choice, independently draw a sweep using `common` divided by its sum, then draw any of its five contacts uniformly. These positive weights convolve w with (1,3,3,1)/8, so this also gives K by sweep 24. It is shortest among positive sweep weights. D₀ through D₂₀ are independent by rank modulo 101. Thus the first polynomial annihilating the sequence is proportional to (z−1)w(z). Every polynomial recovering K is divisible by w(z). If its degree were ≤22 the second factor would be a+bz+cz². Positivity at both ends requires a,c≥0 and 65536b≥172032 max(a,c). The next pair of coefficients makes this impossible since 172032²>65536(65536+329728).

**Shorter local choices.** Solving for individual contact weights gives two exact identities.

* For a positive pool the integer check gives 5 Σ weight Pₙ = total K. Numerical linear programming located the support. Rational elimination fixes the weights. The signed functional `dual` in the test exceeds .6 on each of the 42 effects through count 25 and is below −1 on K. It acts on the flattened real then imaginary entries in row order. This excludes every earlier positive pool.
* For signed arithmetic use `signed_weights` divided by `divisor` on the first 24 odd readings through count 14. The error is below 227ε. The first 22 effects through count 13 have rank 22, rising to 23 with K appended, as certified modulo 101.

These bounds require recovery for all mixtures on this support. The uniform coherent marker has zero odd readings, fixing the offset at zero. A linear functional determined by a set of means on all mixtures must lie in their affine span, by perturbing the maximally mixed input in any missing Hermitian direction. A single pooled rate can thus only rescale its effect, with positive sign by positivity. Other instruments or restricted launches can differ.

## Scope check

The independent four-stop general receiver agrees with K to within 5 × 10⁻¹¹ in numerical matrix norm on this sector. Give **both** 291 and 290 colour 2 instead. The same short lottery now gives .793588 at launch and .741500 after one undisturbed sweep. This failure excludes transfer of the marker calibration even at unchanged electric readings. The finite result identifies a conserved mean in one sector. The mechanical and gravitational interpretation requires additional calibration.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.junction_marker"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_junction_marker"
~~~
