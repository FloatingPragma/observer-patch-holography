# Can the observers certify a charged wave in the presence of neutral motion?

**One comparison after the first count bounds the error in every later charge reading on this guide.** If the probability of losing the original spatial pattern is at most one in a million, unresolved neutral order changes any later unconditional charge probability by less than .000023. Sharp launch counts alone give no such guarantee. Three preparations with identical counts produce different apparent frequencies.

[Simulated measurements](neutral_clock.json) · [Source calculation](neutral_clock.py) · [Exact bound and controls](test_neutral_clock.py) · [Unmarked comparison](README.md) · [Separate twelve-holder test](../row_15/neutral_escape.md)

## The measurement

Use the [five cells, electric records and exterior](README.md#the-comparison) of the charged experiment on Level 4. Release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6` supplies the wiring. The ten holders from 1207 to 1237 count continuing records locally, including waits. Each stop uses fresh simulated releases. Keep f = −1 and 0 separate.

Place one lower and distribute a fixed number of uppers among the other nine positions, leaving vacancies elsewhere. Skip the lower when numbering the neutral positions from left to right. The **same neutral preparation in that order** accompanies each lower alternative and is reproducible across trials. This is a product preparation. It can have any mixture or interference among neutral orders. Swapping a lower one step with the corresponding link write preserves this ordering. This gives a physical convention for aligning two lower placements without reading the neutral labels.

Launch a Z ray with the same amplitude in every cell apart from the known factor −exp(ik) per cell. After one count project onto this original five-cell pattern, summing both internal positions and ignoring neutral order. Align placements by moving the lower monotonically to a common position with the calibrated whole exchanges, including every electric write, controlled by the placement register. Interfere that register in the launch basis. Preparation, comparison circuitry, phase alignment and count matching are supplied. No neutral comparison is needed on this arm.

On independent copies measure the [three central returns](README.md#the-comparison) after two and four counts. Let Bₙ = (5Rₙ−1)/2 for their sum Rₙ at n sweeps. A single two-component interior wave requires B₂ = (2B₁−1)².

| One upper, equal magnitudes on nine ranks | First match | B₁ | B₂ | B₂ − (2B₁−1)² |
|---|---:|---:|---:|---:|
| All signs equal | 1 | .999375 | .997500 | 0 |
| Alternating signs | .822222 | .818451 | .599468 | .193824 |
| Middle sign reversed | .857778 | .788754 | .865473 | .531958 |

The table uses f = −1 and k = 0. Both altered preparations miss the clock prediction by more than .18 at both fields and both k = 0 and .1. The joint calculation propagates all 90 placements including the changing fields. The sharp input frequencies and the probability of a lower crossing its first bond agree across all three preparations. Inferring a gap from B₁ alone would give a false reading.

## Why the test works

Write the basis as lower placement times the ordered neutral labels. Every charged contact acts on the placement and its field alone. Every contact between neutral ranks a and a+1 applies

    Rₐ = [(1−i)I + (1+i)Sₐ]/2,

where Sₐ swaps those two ranks. This follows by exponentiating g(I−Sₐ) at g = π/4. During the first matching the lower visits its partner inside cell j. The four other cells rotate the neutral labels independently of which end of j holds the lower. In zero-based indices their product is

    Vⱼ = ∏_{l ≠ j} R_{2l − [l>j]}.

The lower's internal rotation and the common electric phase are the same in every cell. Therefore, for a pure neutral input c the measured loss d is

    M = (V₀ + V₁ + V₂ + V₃ + V₄)/5,
    d = 1 − ‖M c‖² = Σ_{j<k} ‖(Vⱼ−Vₖ)c‖² / 25.

This shows exactly what disappears on summing over the neutral outputs. For zero loss, compare consecutive cells. Common rotations cancel, leaving equality of the two overlapping adjacent swaps on each rank triple 012, 234, 456 and 678. Thus c is invariant under cycling each triple. A binary triple contains two identical labels, so its cyclic orbit already includes every ordering. Every adjacent swap preserves c. They connect all orders of a fixed stock. Hence only the equal-amplitude, equal-phase vector u is passive. All upper and all vacancy are the one-dimensional cases.

For a quantitative bound set P = |u⟩⟨u|. The [integer check](test_neutral_clock.py) proves

    I − M†M ≥ (284/6400) (I − P).

It covers one through four uppers. Exchanging the upper and vacancy names covers the other populations. The entries of 80M are Gaussian integers. Compress 6400I − (80M)†(80M) − 284I to the sum-zero basis eᵢ−e_last. Split into real and imaginary coordinates. A numerical factorization proposes an integer change of basis. Its congruence is checked using bounded integer arithmetic for strict diagonal dominance with positive diagonal. This proves positive definiteness, including nonsingularity of the change of basis. No numerical eigenvalue threshold enters the inequality. Comparing the two end cells alone misses three orthogonal sum-zero directions already with two uppers.

**The bound holds for later comparisons without accumulating a per-count error.** Each visit preserves P and its complement because neutral permutations fix u. On P the entire action is the original lower action, even at the ends. A terminal effect of the form E on the aligned lower placements times identity on the neutral ranks cannot mix the two sectors. The reading is therefore a convex combination of the original prediction and a second probability, with weight outside P at most 6400d/284. The derivation extends by linearity to mixed neutral inputs. It applies to other lower launches with the same independently prepared neutral distribution. Add the absolute first-match error to the observed loss before using this bound. The bound concerns probabilities, with a maximum of one. Angle inversion near zero needs its own uncertainty propagation.

Alternatively measure P on a stopped copy by coherently averaging the neutral permutations with a uniform control and testing its return. Include the failed controls in the yield. The joint probabilities for success and each charged return are exactly the original returns times 1, 1/81 and 49/81 respectively in the table. The [test](test_neutral_clock.py) verifies this independently on all twelve settings. The comparison removes no neutral work from the unsuccessful trials.

This certifies when the [source-derived scalar equation](../row_02/three_cells.md#a-local-action) survives an additional moving population. It leaves the original field dependence and the [half-gap versus inertia discrepancy](shared_ruler.md) intact. It gives no absolute energy, universal clock or natural abundance of the certified sector. A [second early comparison](paired_check.md) covers initially correlated launches. A detector selecting a particular neutral placement or an unrelated guide needs its own test.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_30
.venv/bin/python -B -m "$p.neutral_clock" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_neutral_clock"
~~~
