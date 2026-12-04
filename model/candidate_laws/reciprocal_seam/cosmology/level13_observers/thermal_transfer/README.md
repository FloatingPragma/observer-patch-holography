# Late reports and reversible electric activity

Observer 0 on the complete Level 13 Reciprocal Seam sphere receives each origin's initial sharp load once. Losing incoming traffic does not remeasure that material. The selected receiver catalogue and the terminal signed flux receipts are different readouts. This comparison uses the `20261203-electric-seams-v1` release. The receipt binds the run manifests and sampled native bytes.

## An entropy sign that depends on the readout

Compare 16 middle productive journal versions with the final 16, excluding the zero-payload seal. Pooling their tags estimates the entropy of a random arrival within the block. Averaging the entropy of each version equally estimates a different quantity. The two comparisons have opposite signs on the sealed Level 13 journal. The late block has only 337 origin receipts. The final productive version contributes one symbol, whose measured within-version entropy is exactly zero. The neighbouring Level 202 runs are interior prefixes and their endpoints are neither seals nor matching phases of material evolution.

| Level 13 block | Observer 0's journal versions | First receipts | Pooled bits per label | Mean within-version bits per label |
|---|---:|---:|---:|---:|
| Middle | 24,568–24,583 | 659,798 | 1.149606 | 1.149575 |
| Late | 49,136–49,151 | 337 | 1.192026 | 0.977249 |

Levels 8 and 10 give the same difference in sign. The stationary-label control fixes the actual number of arrivals from each ingress slot at each version. Uniformly allocating the same whole-journal label totals within each slot gives a hypergeometric one-symbol marginal. The code sums the exact integer weights for that marginal, convolves the ingress slots, and evaluates the mean of each nonlinear entropy readout. On Level 13 the late within-version expectation is 0.979332 bits per label. The pooling expectation is 1.144538. A low late within-version estimate does not require a change in the probability law of a source's sharp label. These comparisons assign no physical energy to a load label and measure no elapsed proper time.

## The same finite field comparison on Levels 13 and 202

Within ten geometrical gateways of each nominated central observer, require both sides of every rim seam to agree on its enrollment, precontact loads and outward flux. Select the first pair of fully enrolled hexagons sharing one seam with rim sums `(3,0)` in charge thirds, orienting both rims by the native cyclic rule. Compare this bounded source specification with the corresponding aperture on Levels 8 and 10, including cases with no matching pair. The Level 13 and Level 202 pairs come from independent preparations. This test uses no new sphere or extra repairs.

| Preparation at nominated centre | Matching pairs among enrolled adjacent hexagon pairs |
|---|---:|
| Level 8 | 0/20 |
| Level 10 | 0/26 |
| Level 13 | 3/14 |
| Level 202 radius-3,000 slice | 6/27 |

Declare a two-face field instrument on a replica of each selected terminal flux preparation. Set both initial face fields to zero and advance the source-free electric law with step `1/3`. The only overlaps of rows of the oriented rim incidence `C` are the opposite signs on the common seam, so `K = C Cᵀ = [[6,-1],[-1,6]]`. If `c_n = C E_n`, eliminating the two face fields gives

```
c_1 = (I - K/9) c_0 = (1,1/3)
c_{n+2} = (2I - K/9)c_{n+1} - c_n.
```

The sum and difference of the rim readings separately satisfy scalar recurrences with coefficients `13/9` and `11/9`. The code independently compares the rational recurrence and the native electric implementation over 65 frames, then reverses all 64 field steps. On Level 13 the common-seam endpoints are observers `134217728` and `134217731`. A curl-free projection on the same seams preserves every recorded vertex divergence and stays fixed. The declared instrument and field steps concern this chart, rather than observer 0's journal versions. The two exact rim traces agree over all 65 frames. They provide no ruler for either sphere's horizon or clock for its expansion.

## What a common seam cannot distinguish

Add the closed circulation `Cᵀ(1,1)` in a separate control preparation. It excites the symmetric mode and cancels at the common seam. The circulations preserve the vertex divergence. All common-seam observations agree across the two arms, while a seam on the first rim outside the overlap distinguishes them. On this integrator the exact quadratic invariant is

```
I(E,B) = (||E||² + ||B||² - (1/3) B·CE)/2.
```

The control changes its value by `c_0·(1,1) + (1,1)K(1,1)ᵀ/2 = 8` in the declared squared field units. This is indistinguishability for the selected common seam and divergence measurements. The archived preparation and the added symmetric circulation give different outer-rim records, which the side-seam instrument resolves. This invariant is not calibrated as material energy or heat. To infer a temperature from the sphere records requires a clocked equilibrium response and an energy or work calibration, and to identify plasma requires a discriminating collective charged response on the same construction.

## Replay

Generate the complete observer receipt histogram with `history/stream.py`. Then run

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.cosmology.level13_observers.thermal_transfer.replay \
  "$archive" "$history_directory" --verify
```

The journal reader checks the source manifest, whole-journal count and ingress and load marginals. The native rim test verifies the two kernel hashes, the geometry and electric metadata, and both ends of the selected records. It range-reads bounded rows rather than hashing the complete material arrays. [Counts and exact held checks](receipt.json)
