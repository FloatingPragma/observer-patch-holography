# Curvature and a common rest energy on the collider ring

A signed translation reader, two clock exposures and a current meter observe the same prepared ring mode. Across the 396 exchange settings, one cosine band fits all three instruments with inverse curvature **0.99709 to 1.00294** in ring units (bounds rounded outwards). A positive relativistic branch with one rest energy and one freely fitted propagation speed fails from the clocks alone on both boards. Three settings suffice on each board. Each of the six settings individually passes the collider's momentum–current ratio test. [Pointer sums](counters.jsonl) · [Results and witness addresses](result.json)

## Which apparatus the observers read

Six booked collider fixtures supply circuits of 18, 24 and 30 ports, two fixtures on Level 13 and four on Level 202. The commissioned exchange interpreter builds the homogeneous cycle at each length and prepares every signed nonzero translation mode below Nyquist. A fixture supplies a route address and a pointer seed. The same ring dynamics run at both levels. The original sharp formation, this coherent apparatus and a freely recoiling defect are distinct preparations. The archived work holds at the births have their own energy meters. A transfer of the curvature to those births would require a translation, clock and work reading of the same released charged stock. [Material apparatus](https://github.com/muellerberndt/large-defect-collider/blob/a08d3f44a9f9a5b7c048dfb73780d8423566e2f6/science/MATERIAL_EXCHANGE.md) · [Mode preparation and simulated pointers](https://github.com/muellerberndt/large-defect-collider/blob/a08d3f44a9f9a5b7c048dfb73780d8423566e2f6/docs/LSS/recoil-spectrum.js)

## What transfers between boards

Let `p = 2π |mode| / ring_length` be the magnitude of the translation phase in radians per port, and orient the signed current along the measured momentum. For the cosine band the relative clock frequency is `K = A(1 − cos p)` and the oriented speed is `v = A sin p`. Twelve Level 13 clocks at the lowest positive and negative modes constrain the amplitude to [0.88390, 1.08611]. All 384 other exchange settings admit one common amplitude inside it. Fitting the amplitude interval on all 132 Level 13 clocks and fixing its midpoint at 0.999881581 predicts **both** clock and current inside their separate intervals in **264 of 264** Level 202 settings. These are held-board tests within a specified band family.

The fitted inverse curvature is `1/A`, in units with port step, exposure and ℏ set to one. The quadratic approximation has a controlled domain within this band. Taylor's inequality gives relative discrepancies from the quadratic frequency and its linear current of at most `p²/12` and `p²/6`, respectively. Fitting the *exact* parabolic formulas with a common coefficient fails once the sampled band includes `|mode|/length = 1/6` on either board. This derives the curvature of an observable in the commissioned apparatus. An absolute mass unit or an assignment to an electron would require additional observations.

The finite rings also give an exact limit on this inference. Their lengths divide 360. Adding `ε(1 − cos(360p))/360²` to the dispersion preserves the frequency and current at **every** booked mode, including both signs, while shifting the zero-mode second derivative by ε. Thus the measured interval for inverse curvature uses the specified nearest-neighbor band. The records alone allow other dispersions with different curvature.

## A joint test using the clocks alone

For rest energy `R ≥ 0` and speed parameter `c > 0`, a relativistic branch requires `c²p² = K² + 2RK`. For each measured energy interval [L,U] its allowed values of `c²` lie between `(L²+2RL)/p²` and `(U²+2RU)/p²`. A common speed exists exactly when every lower line lies below every upper line at the same nonnegative R. The smallest incompatible nested band on both boards ends at `|mode|/length = 7/24`. The sampled band ending at 5/18 admits a solution. On Level 202, the length/mode pairs 30/+4, 24/+6 and 24/+7 at fixture 4290827250 already exclude the common shell. This result uses the linear identification of translation phase with momentum across modes. [Projection, subset reduction and independent current check](study.py)

Three matched Dirac reference preparations use speed 0.8 and rest energies 0, 0.45 and 1.3, supplied as calibration inputs. With the speed free in the inverse calculation, their clock-only rest intervals are [0, 0.00770], [0.42250, 0.47831] and [1.17501, 1.44680]. The specified parameters also predict both clock and current on every one of the 1,188 reference settings.

## Counts, uncertainty and reproduction

Each line of the deposit identifies the board, fixture, ring length, interpreter and signed mode, followed by six positive counts and one signed current sum. The six counts are the two quadratures at translation, short exposure 1/4 and long exposure 4, with 65,536 draws per quadrature. Each exchange edge contributes 32,768 oriented draws with outcomes −1, 0, +1. The reference instrument uses one binary spinor meter. The source replay checks every full collider reading against its SHA-256 entry before reducing counts.

The intervals allocate 0.01 across seven bounded sums at each of 1,584 settings by a union bound under the collider's independent-draw pointer model. This covers the nested-band search, both signs and the choice of incompatible subsets. It is a finite-count interpretation of deterministic seeded simulations. The early clock uses the apparatus's principal phase branch. The analysis verifies a unique winding at the long exposure and a unique allowed translation mode from the counts. No external mass measurement sets any parameter.

```sh
python -B -O -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.collider_dispersion.study --verify
node model/candidate_laws/reciprocal_seam/openwave/row_02/collider_dispersion/replay.mjs /path/to/large-defect-collider
```

The second command uses the collider checkout at `a08d3f44a9f9a5b7c048dfb73780d8423566e2f6`. It authenticates the ring interpreter, WASM, route menu and ordered receipt register. [Source replay](replay.mjs) · [Upstream receipt register](https://github.com/muellerberndt/large-defect-collider/blob/a08d3f44a9f9a5b7c048dfb73780d8423566e2f6/docs/LSS/data/momentum-receipts.bin)
