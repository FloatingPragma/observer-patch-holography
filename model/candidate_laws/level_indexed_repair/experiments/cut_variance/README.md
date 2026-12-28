# What can observers infer from a closed boundary?

A group of observers comparing every payment across a closed boundary can recover exactly how many units were admitted inside during a clearing. On the bounded Level 202 run, they counted four even as the four sources moved among eight enclosed sites. The result bears on the proposed explanation of excess galactic gravity, which needs a measurable source and its radial dependence.

## The instruments

Four independently controlled stations share one settled bank. Each switch either moves one grant to a nearby alternative (four grants in every exposure), or turns a grant on or off at its original station. At each of two seeds, on complete Levels 0 and 3 and the bounded Level 202 preparation, we acquired all 16 settings of both experiments. These are 192 acquisitions. The baseline and four single switches forecast the eleven other settings. Grants and mixture weights are laboratory inputs. The native repair performs every payment after admission. [Plan before acquisition](PLAN.md) · [Native acquisition](acquire.py)

Each endpoint dates a payment in its own journal. Positive across a single door runs from lower to higher address. Positive on a closed boundary is outward. The archived suffixes contain each changed home's local payment sequence and the opening dates and ticket counters. The reader pairs each working transfer, checks its bytes and route order, and verifies each station's balance. A separate grant after clearance probes the next payee. [Receipt checker](verify.py) · [Per-door results](readings.json)

## A single door can saturate

Across all settings of each menu, every working door outside the source sites spans at most **one net ticket** on all six preparations. Two nonzero additive integer increments require a span of at least two tickets on their four joint settings. Of 1,270,368 two-switch comparisons with the other two switches fixed, 3,835 had two individually responding sources. Every one failed addition at the joint setting. [Independent bilateral decoder](remote_span.py) · [All contact and clock comparisons](remote-span.json)

On whole Level 3, seed 1500, stations 32 and 193 read zero for the empty opening and −1 for every nonempty subset. All four individual sources reach the detector. It cannot count how many were present. The actual variance over 16 equally weighted settings is **15/256**. Adding the four isolated variances predicts **1**. At bounded Level 202, seed 1499, on door 60–89, an incorrect forecast gets the variance exactly right at 1/4 under equal exposures and misses four individual settings. Unequal exposures distinguish the two variance forecasts as well.

A fresh probe reads a different consequence of these preparations. On whole Level 0, seed 1499, moving just the first source or just the second gives zero net on door 14–29. After the same test grant, station 14 pays **13** in the first case and **29** in the second. Its complete prior issue count and opening hand predict both payees.

Counting all incoming tickets on one observer's own clock changes the outcome. On complete Level 3, seed 1499, in the location experiment, home 134 reads exactly 4 + U₀ − U₂ new credits on the 16 settings. The variance is 1/2. The second seed gives no exterior clock that adds two nonzero contributions on this menu. On bounded Level 202, seed 1499, observers 32 and 34 independently count the same increment, 6 − 3U₁ − 3U₂, across all settings on that preparation, although their starting credits differ. At seed 1500, 34 counts seven throughout and 32 counts eight or nine. A common reading on the first opening does not calibrate a universal clock rate. [Independent clock reanalysis](REMOTE.md)

## A complete boundary does add

As a follow-up, start at home 0 and include successive rings of working neighbours. Stop before any station in the region has an absorbing door. Every crossing has both paid halves. Hop count specifies which homes compare books. Giving their boundary a physical area or radius requires another measurement. We checked **72** boundary and preparation combinations. [All cuts, settings and sector counts](shells.json) · [Boundary calculation](shells.py)

Let Q be outgoing minus incoming tickets over all boundary doors. Each working home starts and ends with one unit. Its outgoing count minus incoming count equals its admitted grants. Summing over homes cancels every internal payment. Thus Q equals enclosed grants. For independent switches Uᵢ with changes bᵢ, this gives the actual joint response and its variance for equal odds:

    Q = Q₀ + Σ bᵢ Uᵢ                  Var(Q) = Σ bᵢ² / 4.

The finite balance holds on each setting regardless of its probability. The variance statement follows by averaging over independent fair switches. [General finite proof](CutVariance.lean)

| Preparation and region | What observers compare | Result |
|---|---|---|
| Whole Level 3, seed 1499, four hops from 0, 27 doors | Independently turn on deposits at four fixed sites. Three lie inside. | Q counts the three inside switches. Mean 3/2, variance 3/4. |
| Same region and seed | Move the four deposits among their alternative sites. | Q stays three. The two halves of the boundary each have variance 15/64 and covariance −15/64. |
| Bounded Level 202, seven hops from 0, 48 doors, both seeds | Independently turn four enclosed deposits on or off. | Mean two, variance one. |
| Same Level 202 regions | Move the four deposits among eight enclosed sites. | Q is four on every setting. Variance zero. |

The two halves are a fixed partition by ordered contact address. Physically calibrated angular sectors require an additional instrument. Independent source switches can give correlated sector readings.

## What follows for gravity?

Variance addition is derived for the complete signed ticket count on these clearing preparations. With fixed enclosed funding that count has zero variance under internal rearrangement. Assigning its root-mean-square fluctuation to positive gravitating mass would require an independent response at ordinary gravitational coupling. The galaxy-profile theorem also uses cut spacing in proper distance and source variance per independently measured ordinary mass. A count of doors supplies neither calibration. [Per-cut gravity theorem](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/PerCutCollarComposition.lean) · [Gravity row tests](../../openwave/GRAVITY.md)

## Replay

From this directory run:

~~~sh
python3 -I -S -B verify.py
python3 -I -S -B shells.py
python3 -I -S -B remote_span.py
~~~

To regenerate the native run for a single book, execute `python3 -I -B acquire.py 3 1500` with NumPy and the native engine available. Levels 0, 3 and 202 and seeds 1499 and 1500 cover the six files. The command compares decompressed bytes with the archive. From the repository's `Lean/` directory run `lake env lean ../model/candidate_laws/level_indexed_repair/experiments/cut_variance/CutVariance.lean`.
