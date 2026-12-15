# The first local charge record sensitive to correlations between two triples

**On write 6, C sees a lower with probability .43161343 in the joint preparation and .47740577 on matched independent triples.** On write 5 C already distinguishes different BFA preparations, but cannot see the difference between these two trials. The excess on 6 detects correlations across GHI and BFA. It cannot by itself distinguish entanglement from shared classical randomness.

## 2a · Preparation and readings

Use the [nine-holder reference](nested_screen.md) from the Level 202 radius 3000 chart, manifest SHA-256 [in the receipt](probe_paths.json). Discard CDE without reading them. Keep HGI and FBA together or prepare their separate marginals independently. Install fresh lowers at C and D. Use the [eight-holder registration](joined_probes.json) with its stated flux and fixed exterior. The following are predictions on simulated fresh preparations, with no intermediate readings.

Count each holder's own continuing records from this new release, including waits. Align by the recurring contacts CB with GI, CD with BF, DG with BA, then GH. Read the local lower flag, or compare the two ends' common C to D electric mark in thirds, \(w=4(1-\#\text{ lowers in CBFA})\). All trials count.

| Readout | First differing write | Joint minus independent at reference |
|---|---:|---:|
| C lower | 6 | −.04579234028 |
| D lower | 6 | +.04579234028 |
| Mean w | 6 | +.18316936111 |
| Nonzero w | 6 | −.04579234028 |
| G lower | 7 | +.01759525550 |
| H lower | 8 | +.01718273392 |
| I lower | 9 | +.00507253498 |

Absolute errors below .0025 in each of two frequencies suffice to distinguish even I at 9. This is a required precision, with no archived trial count assumed. The comparison concerns a prepared correlation, without a new signal sent from either end at release. It supplies no propagation distance or gravitational response.

## 1 · Why these are the first such writes

Through write 4 every tree edge is used at most once. Final lower counts on the two sides of each cut determine the unique transfer on that edge. On any such path a turn between positives is unitary on colour. A lower transfer or its alternative has colour-independent weight. Thus the entire layout distribution is independent of the original colours.

At 5 the past of CB can include CD at 2 but cannot include DG at 3. Each link's flux changes only on its own exchange. Consequently C's and B's new local probabilities depend at most on BFA. At GI, I was positive throughout the first sweep, so the lower probability at I depends only on the previous lower probability at G and the fixed leaf transfer. G follows by conserving the number on GI. No other local flag changes. After CD at 6 the first new opportunities at G, H and I are DG at 7, GH at 8 and GI at 9. The table shows that each is effective.

At 6 only C can change the total number in CBFA relative to 5. The simultaneous BF exchange is internal. Hence the difference of means of w is −4 times C's difference. Also w can be +4 only with both lowers outside CBFA. This requires DG at 3 to send a lower from D to G, followed by CD at 6 sending the remaining lower from C to D. The first transfer has a fixed scalar weight given a lower at D. The return turn of G with D is still in the future. The second transfer has a fixed weight given C lower and D positive, independent of D's colour. Tracing out HGI therefore leaves only the BFA marginal in this probability. Since w takes just −4, 0, 4, the nonzero difference equals C's. Removing both CD turns but keeping their idle phases eliminates the joint excess for every local flag through 9.

## Independent verification

[Path sum](probe_paths.py) · [Tests](test_probe_paths.py) · [Rounded intervals](probe_paths.json)

Follow six distinct *indices* of the original colour slots, without marking those slots physically. For each incoming word take its full electric phase from the seven cuts. For each active edge let \(h=(w_{\rm swapped}^2-w_{\rm in}^2)/216\) for that edge, \(g=\pi/4\), \(k=\sqrt{g^2+h^2}\). The stay and swap factors are
\[
e^{-i(g+h)}\left(\cos k+i h\sin k/k,\quad i g\sin k/k\right).
\]
Sum coherently over histories ending in the same lower mask. For final permutations P and Q with amplitudes a and b, add \(\bar a b\langle P^\dagger Q\rangle\). No distinguishability of equal colours is assumed.

In the joint arm evaluate the permutation on the original determinant columns extended by identity on CDE. On the independent arm use \(\operatorname{tr}P=3^{\#\mathrm{cycles}(P)}\). The local reference is \(I/27\). Per unit change of the [switch frequency](price_noise.md), the local derivative is
\[
(-4 I+6\sum S_{ij}-9\sum P_{\rm 3-cycle})/60.
\]
The test checks equality of all six permutation expectations on each triple exactly. They suffice because both constructions are invariant under common colour rotations and permutations span the three-site rotation commutant. In the receipt each row gives the independent reference and slopes for the first four centred cosine directions of the nine-holder sweep, then the joint reference and slopes in the same order. The supplied rates are the switch derivatives for HGI and FBA. A product of perturbed marginals also has a quadratic term which cancels from a centred difference.

The source traces are rational. Complex ball arithmetic at 144 bits verifies unique rounding of every entry to the nearest \(10^{-16}\). Run from the repository root with `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.probe_paths`.
