# Which free oscillations can the neighbours isolate?

[Try a recorded opening](https://ldc.floatingpragma.ai/catalogue.html#pairs/live/38077-38078/0) · [All pair comparisons](pairs.json) · [Counts and column names](spectrum.json) · [Design](DESIGN.md) · [Independent calibration](control/README.md)

Consider the local outward readings on the eleven seams around faces 38077 and 38078. Orient them as in the second row of the table and add each reading times its coefficient. The two circulations in the archive are 0 and 3 in thirds of e. Subtracting them gives **−3**. Given a matched incoming field and no further current, the next two readings must be **−2/3 and 59/27** under the declared field step. A different opening at shot 2 gives zero throughout this comparison. The direction of the reading is fixed by the orientation of the two loops.

This is an inference from a collective measurement. Each named endpoint can check its neighbour's opposite sign. A participant needs the other copies to form the sum. The [address lookup](https://ldc.floatingpragma.ai/observer-records.html?offset=1360103509) and the pair table identify the observers by native offset, slot and port. The stored acquisition supplies the opening sharp changes only. The subsequent readings are exact simulation predictions. We have no receipt showing that observer 0 acquired the combined signal.

## What can be inferred from a line?

| Field eigenvalue λ | Comparisons | Independent directions | Nonzero from shot 0 | Nonzero for at least one sharp draw at fixed repairs |
|---:|---:|---:|---:|---:|
| 6 | 90 | 89 | 15 | 39 |
| 7 | 1,099 | 1,086 | 218 | 386 |
| Total | 1,189 | 1,175 | 233 | 425 |

The angular rate is arccos(1 − λ/18) per matched comparison. Those two rates cannot identify the locations. The 90 pairs at λ = 6 have no common seam. At λ = 7, 1,082 pairs share one seam and 17 share two with unequal areas. **No positive mode has a single-face support.** This exhausts one- and two-face supports among the 29,993,710 closed faces with certified adjacent faces in the chart below. Patterns supported on three or more faces may add lines and degeneracies. A mode here can remain localized indefinitely. Propagation, equivalence across detector arrangements, mass, species and completeness for arbitrary Level 202 excitations are open. The [separate closed 27-face experiment](../free_modes/README.md) has different boundary conditions.

Read each line of the JSON array using the column names in the counts file. Face IDs here start at one in the order of first native dart after merging, scoped to this run and chart. Each pair lists its possible opening projections and the first local shot witnessing each. The last column contains the full contributing comparison list. Only shot 0 supplies the deposited seam values. For a new shot the [sharp draw](../free_modes/preparations.py) uses the same seed and both offsets. The exact sweep found all binary choices on each support. This is a separate existence test per support, without any assertion of joint independence across pairs. A zero projection on one detector leaves orthogonal signals unconstrained.

## Which comparison is independent of the exterior?

Take release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Use both enrollment receipts. Observer 0 at offset 1597151118 belongs to a set of 93,472,853 owners joined within the reporting core. Of the rest, 246,590 have no way into that component and 2,238 could join through an unknown exterior. Path membership differs from a journal arrival. The [journal](../README.md) has 91,149,110 origins.

Apply [c2 and c3](../../../SPEC.md#declared-construction) conditionally to a completion of that chart. They specify the face operator and the alignment of record counts. They were declared for complete spheres. No global time coordinate is used. The [mesh reader](mesh.cpp) traces native faces in cyclic slot order and merges across every gateway outside the selected enrolled graph. Incomplete contours and the sides of uncertain enrolled gateways contaminate the whole touched merge. Zero is a dependency marker, never a face on which to impose a boundary value. Of 46,843,056 complete native contours this leaves 30,020,118 certified merged faces, equal here to the internal connected cycle count E − V + 1.

Let C have left and right entries +1 and −1 at each seam. They cancel for a bridge. K counts native corners, A = diag(K/6), L = CᵀC. Compare matched openings with the same incoming E and B, taking the sharp changes for E₀ and B₀ = 0 in the difference. This reference is a calibration. No extra current, booked exchange or change of enrollment follows. At h = 1/3,

    B′ = B − h A⁻¹ Cᵀ E
    E′ = E + h C B′.

Circulation t = CᵀE₀ is obtainable by summing outward copies. The first increment on a seam from left face a to right face b is −(2/3)(tₐ/Kₐ − tᵦ/Kᵦ). At offsets 1359216640 and 1362100224 the opening is zero. With turns 0 and −3 and corner counts 6 and 24, the increment is −1/12 at the first endpoint and +1/12 at the second.

Of 123,492,970 internal enrolled contacts of this component, 83,247 touch uncertified sides. On the 4,611,722 confirmed bridges there is no field increment. Among the remaining **118,798,001** comparisons, **29,173,943** first increments are nonzero, **27,261,822** starting with zero sharp change. Dual distance to a missing face gives a conservative number of exact initial steps for this opening. A first kick needs only the incident E values. Every subsequent kick uses B and its immediate neighbours via L. Thus by induction the smaller of the two side distances suffices. See [finite support of powers](../../../../../../Lean/Screen/FaceStepCone.lean) and the [area identity](../../../../../../Lean/Screen/AreaWeightedFaceStep.lean). The count at depth at least 100 is 106,105,783, at least 1,024 is 21,246,801, and at 1,772 is one. These are coverage guarantees, irrespective of whether the reading changes.

The seam increments are differences of face potentials. The [listener forest](measure.cpp) spans 75 connected blocks on the interior dual graph, including 66 isolated faces. Its 30,020,043 retained readings recover all the increments by signed path sums. Maximum tree height 3,960 gives a conservative error bound of 7,920 times a uniform absolute reading error. The incidence rank proves minimality among simultaneous scalar linear readers for arbitrary face potentials. With B₀ fixed, arbitrary electric kicks still span the face differences on a connected completion because the full incidence has only the constant face null vector. The weighted mean restriction disappears in differences. This rank statement does not assume all real amplitudes occur as one sharp preparation. The [second reader](panel.cpp) checks all endpoint signs, circulations, path roots, depths and the complete count independently of the dual arc traversal.

## Why the pair test is exhaustive on its domain

For a positive eigenvalue Lu = λAu, summing components gives zero area-weighted mean. This excludes one face. On two faces write uₐ = Kᵦ/g, uᵦ = −Kₐ/g with g = gcd(Kₐ,Kᵦ). With w the multiplicity of shared nonbridge seams, every outside face k must satisfy

    wₖₐ Kᵦ = wₖᵦ Kₐ.

Conversely these equalities make Lu vanish off the pair. Its two remaining entries sum to zero, giving the eigenpair with λ = 6(dₐ Kᵦ + wₐᵦ Kₐ)/(Kₐ Kᵦ), where dₐ counts the nonbridge sides. These equalities survive every allowed exterior completion. The search tests adjacent pairs directly. A nonadjacent partner must share every neighbour, hence it occurs in the list reached through a minimum-degree neighbour. Integer checksums only reject unequal vectors. Every survivor is checked at every outside neighbour and by direct multiplication in [study.py](study.py).

Overlapping pairs have a nonzero A inner product and hence the same eigenvalue. A linear combination eliminating the common face gives the third pair. Each complete group of k faces gives k − 1 independent differences. Fourteen groups of three remove fourteen redundant comparisons. The dimension describes the span of supported patterns. One opening need not excite that whole span.

Observers can read X = uᵀCᵀE. Put Y = uᵀAB. The two projected comparisons obey

    Y′ = Y − X/3
    X′ = X + λY′/3
    X₁ = (1 − λ/9) X₀
    Xₙ₊₂ = (2 − λ/9) Xₙ₊₁ − Xₙ.

The third identity uses Y₀ = 0. The recurrence follows by substitution and is exact for as many matched records as the program provides. It establishes persistence of a nonzero projection because both roots are distinct and have unit modulus. With individual errors bounded by ε, the projection error is bounded by ε times the sum of absolute seam coefficients. The data and checks use exact arithmetic.

## Controls and reproduction

The [Collider comparison](detector.mjs) loads each pair, its neighbouring faces and all their nonbridge sides. It clamps the outer edge only in the control. The recorded projection and the same projection with altered neighbouring magnetic readings meet all 38,048 predictions through 16 steps. The altered environment changes individual monitored signals for all pairs. A calibrated launch E₀ = Cu stays confined. A launch on just the first face leaks on every test. Every inverse returns to the opening. An independent [full-sphere audit](control/README.md) checks positive, negative and cropped controls against brute force. The all-step inference comes from the projection equations.

Use Python 3.12, NumPy, Node 22+, a little-endian C++17 compiler, the [mounted release](../../../RUNS.md#local-data-and-collider) and an adjacent Collider checkout. Use a fresh scratch directory with at least 4 GB free. The intermediate arrays allow exact record lookup. The reader rewrites the scratch files on each run.

```sh
python3 -B study.py --scratch "$(mktemp -d)" --verify
(cd control && node audit.mjs)
```

Override with `--archive DIR` pointing to observations, `--material DIR` for a byte-identical local material copy or `--collider DIR` for a different checkout. Verify mode checks the manifest, material hashes, field engine and both committed receipts.
