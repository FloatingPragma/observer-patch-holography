# When do the records fill their available capacity?

[Exact calculation](entropy.py) · [Terminal records](entropy.json) · [Independent integer propagation](test_entropy.py) · [Registered release](../../SPEC.md#the-local-comparison)

**A two-dimensional encoding alone cannot ensure stationarity.** Even on the same two-dimensional carrier, using the same two distinguishable words, 12 and 16 obtain either a fair reading or a 1 to 3 split under the same operation. The entropy slope vanishes in the first case and has magnitude ln 3 in the second.

There is a positive result for a specified register. At the first complete sweep of two contacts, observer 0 and the two outside owners obtain four equally probable joint words from a sharp launch. Grouped by the colour at 0, these have **2, 1 and 1 exterior completions**. The resulting reference saturates the record bound with nonzero and exactly opposite entropy and completion slopes. If the register is enlarged to all six arrangements, even the colour probabilities at 0 stay separated from their saturation values for every coherent count from this launch.

## A preparation with a fixed outside

Use the enrolled Level 1 path and matched release counts. Prepare colours 1, 2 and 3 at 0, 16 and 12 respectively. Each has charge +1 in thirds. Hold a lower at 3 with charge −3. The exact resting gradient on the complete enrolled chart gives outward readings −1 on 16–12 and −2 on 0–16. Both are bridges. All swaps preserve each local charge and the whole gradient. The transverse field can evolve identically on every arm. These are supplied initial stocks on verified wiring, distinct from the archived primary loads.

Use A for the first exchange on 16–12 and B for the next on 0–16. On fresh copies each owner reads its terminal colour after counting releases from the agreed launch, with no intermediate material measurement. Use the common colour basis. The exterior word is the ordered pair reported by 12 and 16. Its missing colour identifies the reading at 0, so the exterior encoding of this register is lossless. A duplicate report adds no new completion.

Remove the common electric and exchange phases. The [exchange](../../dynamics.py) becomes (I+iA)/√2 on the first comparison and (I+iB)/√2 on the second. Write e for the sharp initial word. The one-sweep menu follows by taking each of the possible stays and exchanges on these two contacts, before computing the weights. The cycle operator W = (I+iB)(I+iA)/2 gives the amplitudes below.

| Outcome | 0 | 12 | 16 | Sharp amplitude | Sharp probability | Control probability |
|---|---:|---:|---:|---:|---:|---:|
| e | 1 | 3 | 2 | 1/2 | 1/4 | 1/8 |
| A e | 1 | 2 | 3 | i/2 | 1/4 | 3/8 |
| B e | 2 | 3 | 1 | i/2 | 1/4 | 1/8 |
| BA e | 3 | 2 | 1 | −1/2 | 1/4 | 3/8 |

The control starts in (e + exp(iπ/6) A e)/√2. Stop after A alone and the sharp and control laws are (1/2,1/2) and (1/4,3/4). The same wires, charges, record capacity and terminal menu distinguish them. After both contacts the control gives p = (1/2,1/8,3/8) at 0. A transfer from colour 3 to 2 leaves the completion term fixed and raises the interior entropy at rate ln 3 per unit probability. A separate changed-law control replaces π/4 by π/6 on both contacts. With the same sharp input the four probabilities become (9,3,3,1)/16.

## Which stationarity premise closes?

For interior probabilities p and completion counts d, let Z = Σ dᵢ and p* = d/Z. On this fixed register

    H(p) + Σ pᵢ ln dᵢ = ln Z − D(p ∥ p*).

The [paper's record theorem](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1016) and [capacity appendix](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L5076) separate the counting identity from a statement about proper geometry. Here Z = 4. The sharp launch produces p* = (1/2,1/4,1/4) by evolution. No postselection, probability weighting or requested entropy enters that launch. Thus the log-reference error in [TileCapacity.fixed_volume_capacity_bound](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/TileCapacity.lean#L91) is zero on this menu. The [uniform_word_transfer](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/TileCapacity.lean#L82) identity applies to all normalized transfers.

For a two-sided change t from 1 to either 2 or 3, reduce both colour-1 word probabilities by t/2 and add t to the target word. Keep the displayed phases and take |t| < 1/4. The derivative of H at zero is +ln 2 and that of the mean log completion count is −ln 2. The two directions span the normalized tangent plane. To exhibit admissible amplitudes in the comparison space, prepare W† times the changed terminal vector. The code checks both signs at |t| = 1/16 through the release solver. These are **supplied variations** with the two other terminal probabilities exactly zero. They do not establish spontaneous production of the variations or their fixed proper volume. They play no role in selecting the sharp reference.

The [parent preparation test](../../../reciprocal_seam/openwave/row_26/causal_stationarity/PRIMARY_REFERENCE.md) obtains a fair projected reference from weighted primary loads on two other apertures. The [biased-input control](../../../reciprocal_seam/openwave/row_26/causal_stationarity/SELECTED_REFERENCE.md) shows how a constant acceptance probability preserves an existing bias. Here the selection mechanism is the equal-price release on a sharp input. These comparisons have different record algebras.

**Still open.** To apply [StationarityReadout.saturated_ceiling_on_fixed_volume_path](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L40) one needs the same regional entropy, proper area, volume and allowed variations. On the finite probability model the required independent calibration is ln dᵢ − η Aᵢ = c + λ Vᵢ, up to any further constraint rows. If all volumes are equal the first colour must have an area larger by ln 2 / η than either other colour. Any ruler using only the unchanged gradient and fixed propagation gives equal readings and misses this transfer by ln 2. Another decoder could distinguish the words. No measured proper area, regional stress, refinement law or Einstein equation follows from the probability calculation alone.

## Why waiting cannot fill the six-word register here

Allow all permutations of the three colours. Each interior colour has two exterior completions, so saturation requires p = (1/3,1/3,1/3). All six words occur at count six, when 0 sees (10,17,37)/64. The following obstruction covers every count without extrapolating a time series.

After m complete sweeps a further A leaves the distribution at 0 unchanged. Put E = I+BA+AB, O = A+B+ABA and P = I−E/3. Direct multiplication gives WE=iO, WO=iE, P²=P and (WP−3P/4)²=−7P/16. For θ = arccos(3/4), use

    c = cos(mπ/2),  t = sin(mπ/2),  x = cos(mθ),  y = sin(mθ)/sin θ.
    Wᵐ = (c E + i t O)/3 + x P + y (WP−3P/4).

Define X = 4c+8x, Y = 4c−4x−3y, Z = 4c−4x+3y, U = 4t+2y, V = 4t−4y. The three probabilities, multiplied by 144, are X²+U², Z²+U² and Y²+V². The calculation verifies the underlying matrix identity symbolically.

All possible (x,y) lie on 16x²+7y²=16. Simultaneously reversing c,t,x,y preserves the three probabilities. It suffices to use (c,t) = (1,0) and (0,1). Divide [−1,1] into 512 closed intervals of width 1/256. Integer square roots bound both signs of y on each interval, rounding outwards. Bound each linear form by its central value plus or minus its absolute coefficient times each coordinate radius, then square the intervals. On every resulting box some probability differs from 1/3 by at least **32575/589824 > 1/20**. This is an exact bound over the entire ellipse. A separate test propagates Gaussian integer amplitudes in a different owner order for counts 0 through 256.

**Changing the record schedule.** Read the full word after each sweep and use it as the next sharp input. This adds a monitoring and preparation operation. The resulting transition matrix T = (I+B)(I+A)/4 satisfies T²−J = (T−J)/4, where J has all entries 1/6 and TJ = JT = J. The last-word distribution converges to uniform from any sharp start with error shrinking by 1/4 per additional sweep. This gives saturation in the limit for that terminal register. The history of all intervening reports is a different register.

## Replay

Release `20261203-electric-seams-v1`, Level 1, seed 2026120113. Mounted manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. Run from the repository root. Omit `--mounted` for the deposited chart alone.

    .venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v4.openwave.consensus.entropy --mounted
    .venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/consensus/test_entropy.py
