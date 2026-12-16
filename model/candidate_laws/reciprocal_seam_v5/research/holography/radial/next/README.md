# What the next comparison identifies

**2a · Signed field.** At 1,383 contacts across five v5 spheres, both homes made their third visit together. Read only earlier charges, earlier peer transfers and the second peer's load report. Before opening either target record these measurements predicted all **2,766 incoming charges** and fixed **2,544 incoming loads**. A further 222 loads remained ambiguous. The charged readout resolves 431 changes of load that a copy of the preceding load would miss.

**2b · Third records and depth.** Five pairs identify the angular predictor for the **sum** at a pair. All 1,268 reserved sums agree. Two held Level 8 pairs suffice to exclude a normalized local wave whose deepest contribution cancels at the two ends. A general depth profile can reproduce the entire conditional joint distribution at *every* positive radial coupling. One independent scalar amplitude would break this equivalence for a common link.

[Surface inverse and assumptions](../README.md) · [Frozen predictions](predictions.json) · [Held readings](held.json) · [Prediction code](forecast.py) · [Scoring](score.py)

## The split

Use [campaign 20261216-v5-r13952-02](../../../../cloud/RESULTS.md), SHA-256 `444802462d61062fa3ce4969997db5b008208a4d37e0c8d08a8825509cea250b`, seed 2026120113, sharp shot 0. Take every pair whose two endpoints each have three enrolled visits with this pair last at both ends and whose smaller address is below 8,192. This covers all four small spheres and a bounded Level 8 sample. All earlier tables on Levels 1–4 were available to the preceding study. Level 8 supplies a fresh test of the rule.

The selection uses only reciprocal wiring and order. The forecast authenticates files against the [pinned receipts](../../../../cloud/receipts/), then excludes both target slots, the terminal loads and charges and all private records. The scoring stage first verifies the entire forecast against SHA-256 `292704d1a51685d9bd6d54f74cf01a16a854cef8d0458e38b14a4a54d97e7c0d`. That contract preceded scoring. It contains digests of the complete predictions, including the addresses and admissible next readings. Replacing the held bytes by invalid markers leaves the forecasts unchanged on Levels 1 and 8. The two-pair simplification below was found in examining the angular test.

| Level | Pairs | Incoming loads fixed | Of these, changed | Certain zero current | Shared fair alternatives | Nonzero among fair | Incomplete choice | Angular sums reserved |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 7 | 13 | 1 | 6 | 1 | 1 | 0 | 3 |
| 2 | 28 | 50 | 6 | 20 | 6 | 2 | 2 | 23 |
| 3 | 108 | 197 | 32 | 70 | 30 | 16 | 8 | 101 |
| 4 | 483 | 886 | 152 | 317 | 118 | 59 | 48 | 441 |
| 8 | 757 | 1,398 | 240 | 516 | 177 | 92 | 64 | 700 |

## A past-only prediction from a different home

Let the first two partners of $i$ be $a,p$. Write $J_a,J_p$ for their signed readings at their respective visits to $i$, in charge thirds. If $q_i$ was the opening charge then $i$ enters its third contact carrying $q_i-J_a-J_p$. For the second visit compare $q_i-J_a$ with $p$'s prior charge, found from its own opening and preceding transfers. The paired report held by $p$ gives both incoming loads. Equal loads persist, a strict pair produces two singles and an odd pair exchanges exactly when the charge moves, provided the two charges differ. Equal charge on an odd pair leaves both placements open. This proves the set-valued forecast without accessing the next partner's report.

On Level 8, home 65,632 saw home 144 entering with load one. The earlier transfers predict that **224 will next report 144 at load two**, and 144 will report 224 at load one. Both held reports agree. Their entering charges are $-3,+1$. The two possible electric readings at 144 are 0 and $+4$, with the opposite sign at 224. Both read zero. Across all levels, retaining the opening charge instead would miss 726 next charges. The score checks the forecast also against the held sharp incoming labels at that visit.

With charges $q_i',q_j'$ and unequal entering loads, the registered sharp comparison gives $(0,0)$ or $(q_j'-q_i',q_i'-q_j')$ with equal probability. This includes strict pairs. The split of a strict pair produces the same two possible signed changes as a fair placement. The test verifies all ordered input branches of the [v5 instrument](../../../../dynamics.py). A certain nonzero current cannot be predicted before this fresh choice. There were 332 unambiguous two-outcome pairs and 170 nonzero outcomes. All paired signs agreed. For a control with conditionally independent fair choices at **both ends and across pairs**, the probability of all those agreements is $2^{-332}$. This is the probability under that control given the prefix. The fixed-seed archive supplies one comparison, not an estimate of repeated-shot uncertainties. A relay with a shared choice remains fully compatible.

## Angular identification

Write $b,c,d$ for cumulative changes after local visits one, two and three. Let $M$ sum the three angular neighbours and $S$ sum the two ends of a target pair. Form the row

$$X=S(c,Mc,b,Mb,M^2 b).$$

Require every visit in this stencil to be present. This is a comparison of ordinal records pooled across observers. The stencil need not lie in a single observer's causal past. The preceding load and charge prediction uses only actual predecessors.

The first five independent rows, taken by level and lower address among Levels 1–4, have determinant 48. Their closing readings $Sd$ identify the unique linear predictor in these five columns as $(1,0,0,0,0)$. The other 1,268 complete rows agree, including 700 on Level 8. The first independent five-row blocks on Levels 2, 3, 4 and 8 separately give determinants $-18,-81,252,-36$ and the same coefficients. The result expresses a measured conservation law. The fresh current cancels at the two ends, so $Sd=Sc$.

### Two held pairs decide a class of waves

Take the [local wave class](../README.md) with zero preceding field and zero opening on the screen. Allow isotropic angular blocks $A_j=a_j I+p_j M$ on layers $j=0,1,2$ and spatially constant positive inward links $\beta_1,\beta_2,\beta_3$. The third opening $f_3$ is free. Substituting twice in the recurrence gives

$$
d=(A_0+A_1+A_2)c+
\left[(\beta_1^2+\beta_2^2-2)I-A_1A_0-A_2(A_0+A_1)\right]b+
\beta_1\beta_2\beta_3 f_3 .
$$

The first two terms are exactly in the five columns. Thus if the deepest contribution is absent or is equal and opposite on every held pair, the fitted coefficients force $A_0+A_1+A_2=I$. Nonnegative neighbour weights would then all vanish. In particular normalized angular averages $a_j+3p_j=1$ are impossible. The contradiction survives arbitrary signs of the neighbour weights with that normalization.

Here is the full Level 8 test on two of the held pairs. The ending slots are zero-based.

| Pair | Slots | $X$ | Held $Sd$ |
|---|---|---|---:|
| 20 and 200 | 2 and 0 | $(4,0,4,4,12)$ | 4 |
| 41 and 46 | 0 and 2 | $(0,3,-1,-1,-3)$ | 0 |

One quarter of the first row plus the second is $(1,3,0,0,0)$. Every normalized angular wave predicts 3 in this combination before the deepest contribution. The two measured sums give 1. With zero pair sum of that contribution at least one predicted sum misses by $2/(1+1/4)=8/5$ charge thirds. The bound holds for exact integer inputs, with no fit to the branch frequencies.

## Which comparison is still missing?

Let $F=S_{20,200}f_3/4+S_{41,46}f_3$. The measurements under the normalized wave hypothesis determine exactly

$$\beta_1\beta_2\beta_3 F=-2.$$

An independent measurement of $F$ in the same normalization, fixing the sign and nonzero scale without using the closing readings, would give the link product. For a common link it gives $\beta=(-2/F)^{1/3}$. For distinct links a product leaves their individual values free.

**Equivalence with a shared relay.** Fix any positive links and any angular blocks. For each admissible triple $b,c,d$ invert the triangular equations in layer order. The diagonal pivots are $\beta_1$, $\beta_1\beta_2$, $\beta_1\beta_2\beta_3$. Assign every resulting profile exactly the joint probability of the corresponding triple, retaining the other observed labels as marks. This reproduces the whole sharp joint comparison law, including the correlation of the two arms and every conditional prediction. The construction permits correlated opening profiles. It does not supply a physical procedure for preparing them independently of the desired readings. Rescaling the last link and inversely rescaling $f_3$ leaves the first three columns identical. No further statistic of this same tape can break that freedom. An independently calibrated inward pulse with known amplitude and earlier layers held fixed could test its first returning coefficient. Such a pulse and the common duration of the comparison steps are missing from this archive.

## Replay

Use the RER repository root. Set `observations` to the mounted campaign's observations directory, including Level 8. No network access or new simulation is required.

```sh
pkg=model.candidate_laws.reciprocal_seam_v5.research.holography.radial.next
python -B -m "$pkg.forecast" "$observations"
python -B -m "$pkg.score" "$observations" --check
OPH_V5_OBSERVATIONS="$observations" python -B -m pytest -q -W error \
  -p no:cacheprovider -o consider_namespace_packages=true \
  model/candidate_laws/reciprocal_seam_v5/research/holography/radial/next
```

The forecast accepts `--export FILE` to write every predicted pair before opening the scores. The tests cover all registered two-stock arms, the independent two-pair combination and the rescaling ambiguity, with one additional mounted-archive test.
