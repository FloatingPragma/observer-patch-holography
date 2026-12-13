# Static exposure on the six contacts

**After two matched intervals, holders 9 and 11 record the pair with odd exchange sign on 22.105% of launches.** Reversing the launch sign reduces that joint reading to 0.026%. The same total fraction, 22.131%, reaches the opposite edge in both cases. The mean electric reading is bounded at every duration. The sign contrast varies with the duration.

[Readings](result.json) · [Replay](study.py) · [Independent small circuit check](test_static.py) · [Ordered comparison](../pivot/winding.py) · [Cost of the strict opening](OPENING.md) · [Separate 18–1–3 gauge check](GAUGE.md)

## What changes

Keep the ring 4–7–6–9–11–8–4 and parked arm 4–0–3–1 from the winding test. Use fresh balanced inputs. Holders 4 and 7 start with the upper and lower singles in the two possible orders, with amplitudes (−1,+1)/√2 for the lower at 4 or 7 respectively. Include the corresponding zero or +3 electric record on 4→7. The control changes only the minus sign. Fixed external links contribute a common constant omitted throughout. This is a follow-up calculation on verified contacts of release `20261203-electric-seams-v1`, Level 1, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`.

Supply one matched interval from release across these six holders. Expose all six centres together under one static generator, in phase units per supplied interval,

    H = D + K
    D = Σ f²/108
    K = (π/4) Σₘ(I−Sₘ).

Here Sₘ is the whole outer exchange with the two required link translations, conditional on the pivot. In isolation each exchange term for one interval gives the original half turn. D alone gives the phase of one electric dwell. The terms overlap and need not commute. This tests a different evolution from applying the turns in order. The matching, relative scale and ring selection are inputs. No absolute clock, causal implementation, strict propagation front or gauge result follows.

## What holders compare

On fresh repetitions read the occupied edge and the compensated exchange sign on that edge, retaining both orders coherently. For electric readings use separate repetitions and sum the six squared link readings divided by 18. The exchange contribution can be inferred on separate copies from the six minus probabilities of the whole swaps, each weighted by π/2. Those generators need no simultaneous measurement. The readings below are predicted expectations, without a sampling claim.

| Intervals | Opposite edge | Opposite and odd | Control opposite and odd | Odd anywhere | Exchange K | Electric D | W = 6D |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0 | 0 | 0 | 1 | 1.57080 | .04167 | .25000 |
| 2 | .221310 | .221049 | .000261 | .996201 | 1.44386 | .16860 | 1.01160 |
| 8 | .141760 | .135499 | .006261 | .964253 | .66590 | .94656 | 5.67936 |
| 64 | .158566 | .102974 | .055592 | .479451 | .78163 | .83084 | 4.98502 |

The [unfolding](../pivot/winding.py) locates an occupied edge at j modulo six and the lower at side s. Its flux sum is 3(j+s). Thus the orientation and recorded flux recover j uniquely. A whole move takes (j,s) to (j±1,1−s), so parity of j+s is preserved. Each parity has exchange diagonal π/2 with nearest entries −π/4. The launch has one sharp site in each parity. Pairing the two amplitudes at equal j compares exactly the orders related by one compensated exchange. The odd probability there is half the squared norm of their difference. Reversing one initial sign complements the odd reading within every edge and leaves all intensities, K and D unchanged.

Each summand of K is positive. The static expectation of H equals its launch value π/2 + 1/24, giving **mean W ≤ 3π + 1/4** at every duration. Individual readings can exceed the mean bound. The ordered bare comparison has mean W ≈ 403.59 at count 64. The static test conserves a supplied generator during exposure. The physical preparation cost, switching and correspondence to observer clock records remain open.

## Truncation and replay

Compress both parity chains to |j| ≤ R, retaining the full diagonal at the cut. In the diagonal interaction picture the hopping norm is at most π/2 and each hop changes j by one. Starting at zero the two expansions agree through order R. For x = 11|t|/7 ≥ π|t|/2 and x < R+2 the norm difference is bounded by

    ε = 2 x^(R+1) / ((R+1)! (1−x/(R+2))).

At R = 384 this is below 3.12 × 10⁻⁵⁹ through interval 64. Projection expectations differ by at most 2ε. The exchange norm is at most π, so the error in K is at most 2πε. Both evolutions conserve the same initial mean H, giving the same bound for D despite its unbounded spectrum. These bounds address the cut only. Floating-point results agree to 2 × 10⁻¹⁰ with a larger cut. A separate radius-eight test builds all six exchanges from the original circuit and checks complex amplitudes for both signs.

Run from the repository root. Omit `--mounted` to check the deposited archive alone.

    m=model.candidate_laws.reciprocal_seam_v4.research.pivot_static
    .venv/bin/python -B -W error -m "$m.study" --mounted
    .venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_static"
