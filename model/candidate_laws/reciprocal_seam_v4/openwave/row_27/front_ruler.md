# Can one station predict returns between eight others?

**Two electric differences at observer 650 predict all 56 directed first-return counts and amplitudes between eight stations.** The reconstruction uses the leading edge of the field response. It distinguishes two directions with identical return time and identical flux. A transverse change leaves the central readings intact while breaking a predicted return.

[Readings](front_ruler.json) · [Full replay](front_ruler.py) · [Independent path sums](test_front_ruler.py) · [Earlier harmonic comparison](harmonic_probe.md)

## 2a · What the observers read

Use the same Level 3 sphere as the harmonic comparison, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`. This is a simulated follow-up on the archived wiring, with matter held. Use the [inherited free field](../row_26/crossing_action.md), c5 reference and supplied [unit mirror](triangle_echo.md). In units divided by √18 write p for raw flux and q for potential. Only differences of q enter the readings. Each sender measures continuing records from its own launch, one per field step. Use fresh terminal copies with all outcomes retained.

Observer 650 sends ±.1 on face 237 in potential. At one chosen remote face an enabled mirror adds its own raw flux to its potential after every step. Compare enabled and disabled, taking (on₊ − on₋ − off₊ + off₋)/.2. The same pulses give two local differences, X = q₂₃₆ − q₂₃₇ and Y = q₂₃₂ − q₂₃₇, available on 650's own seams. Take the first pair with a resolved contrast on either seam. **Do not use its count or the flux return in decoding the position.** Keep the flux on 237 as a check.

### Calibration from one-step responses

For signed incidence C, L = CᵀC and area A, the free action gives p′ = p − Lq/3 and q′ = q + p′/(3A). Separate unit responses at 237 and its six neighbours give flux gain 1/3 per incident link around a six-cycle. The first two neighbours against still-blind 257 give potential change per unit flux 1/3. Use two successive directions as unit axes at 60° and **try** the triangular continuation of these gains. Select the patch after inspecting the wiring. The trials are retrospective. No return between remote stations enters the decoder.

In this continuation a site (a,b) with nonnegative integer coordinates lies d = a+b steps away. The earliest outgoing flux is

    H = binomial(d,a) / (3 · 9^(d−1)).

Every shortest path uses d flux gains and d−1 intermediate potential gains. Each ordering contributes with the same sign. The intermediate gains also apply in reverse, and the mirror injects H. Of the reverse paths, fractions a/d and b/d arrive through the two respective neighbours. One count before the centre flux first returns,

    (X,Y) = 3 H² (a,b)/d.

Only these amplitudes select among the 14 pairs with 1 ≤ d ≤ 4. The count prediction is 2d and the flux prediction H². The product H² uses the unchanged **unit** mirror. An unknown gain can spoil distance inference even when the ratio X:Y survives.

| Owner | Face | X : Y | Decoded (a,b) | Count | Flux contrast |
|---:|---:|---:|---:|---:|---:|
| 696 | 236 | 1 : 0 | 1,0 | 2 | 1/9 |
| 690 | 232 | 0 : 1 | 0,1 | 2 | 1/9 |
| 676 | 251 | 1 : 0 | 2,0 | 4 | 1/729 |
| 697 | 257 | 1 : 1 | 1,1 | 4 | 4/729 |
| 689 | 255 | 0 : 1 | 0,2 | 4 | 1/729 |
| 698 | 252 | 2 : 1 | 2,1 | 6 | 1/6561 |
| 703 | 256 | 1 : 2 | 1,2 | 6 | 1/6561 |
| 682 | 240 | 1 : 1 | 2,2 | 8 | 4/531441 |

**Held comparisons.** For a difference (u,v) between decoded positions set d = max(|u|,|v|,|u+v|). Use min(|u|,|v|) in place of a in H. This rotates or reflects the shortest paths into the original sector. Every one of the 56 directed cross returns passes on its sender's clock. The tests independently enumerate all shortest paths on the full chart, including the actual intermediate areas. The area of 240 is two. Its value drops out at a terminal since the first mirror output uses raw flux.

For a separate direction check, 698 and 703 each send back to a mirror on 237. The decoded positions predict that their leading differences toward (257,251) and (255,257) have ratios 2:1 and 1:2 respectively. Both pass. In the 60° convention a ratio 2:1 points **19.107°** from the first axis. An [energy current](front_current.md) weighted by the squares points **10.893°**. The amplitude ratio measures the share of leading paths. Interpreting it as current would give the wrong reading.

Remove only spring 952 between 252 and 256. The one-step calibration, all eight first central pairs, fluxes and return counts stay fixed. The transverse link cannot advance a shortest route from 237. Yet 698's return via 256 goes from **two counts and 1/9 to four counts and 1/324**. The two routes now pass through 257 and 240 with unequal gains. Hence the held readings discriminate between actions compatible with the entire central comparison.

### A source the same observer resolves

Repeat on displaced mixtures as in the [two-dipole experiment](../row_26/flux_pair.md), here with p shifts (x,−x) on 236,232 and (y,−y) on 252,256. Use a fair hidden sign x = ±1 with y = x or −x. The squared difference on 650's third seam, q₂₃₆ − q₂₃₂ at count three, resolves the source. Subtract its square on matched blank copies, averaging both launch signs. Common quantum variance cancels. For the 252 trial the excess is

| Source | Mirror off | Mirror on |
|---|---:|---:|
| y = x | (88/243)² | (91/243)² |
| y = −x | (84/243)² | (81/243)² |

In the free step the electric displacement at three on this seam is (86x+2y)/243. The distant coefficient uses the observed path difference twice, once per remote face. The local coefficient follows by applying I−4L/27+L²/243 to the local dipole on its unit-area neighbourhood. The mirror already acts on y at count one, adding 3y/243 by two further steps. It can do work. Each on or off comparison resolves the difference even with .001 uncertainty per excess. Meanwhile all eight decoded central responses remain unchanged on either source. Linearity cancels the independent background in each signed mean.

## 2b · Which distance is shared?

These stations share a **discrete first-response distance** on this patch. A single conversion of the same directions and unit axes to continuous straight travel fails. Face 251 at Euclidean distance 2 returns by count four, forcing at most one count per unit length. Face 240 at distance √12 returns in (7,8], requiring more than one. This test assumes prompt mirrors, zero additional latency, a uniform central clock and rounding only on final reception.

There is also a speed distinction within the proposed homogeneous continuation. Let eᵢ be the three unit lattice directions at 0°, 60° and 120°. A plane mode has S = Σ sin²(k·eᵢ/2) and sin²(ω/2) = S/9 by the second difference equation. Thus

    ∇ω = Σ eᵢ sin(k·eᵢ)/(9 sin ω),
    |∇ω|² ≤ (1−S/3) / [6(1−S/9)] ≤ 1/6.

Use Σ eᵢeᵢᵀ = 3I/2 and Σ sin²(k·eᵢ) ≤ 4S(1−S/3), taking the directional limit at zero. Even the fastest group speed would need at least 2√42 counts for the round trip to (2,1). The first response takes six. A weak precursor need not measure how fast a narrow packet moves. This dispersion formula is for the regular extension, without assuming periodicity of the physical chart.

With calibrated gains fixed, allow 10⁻⁸ error per raw mean or 2 × 10⁻⁷ per decoded contrast. The threshold .000003 resolves all listed fronts. The closest two ideal pairs differ by more than .0000006 in at least one component. Fainter untested positions need their own onset check. The receipt rounds at 10⁻¹². These are resolution requirements, with no claim of finite sample precision. The formation of a common clock from the supplied records, proper distances, independent radial bearings and a source-dependent change in propagation remain open. This experiment measures field transport and provides no gravitational delay or deflection.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$p.front_ruler"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_front_ruler"
~~~
