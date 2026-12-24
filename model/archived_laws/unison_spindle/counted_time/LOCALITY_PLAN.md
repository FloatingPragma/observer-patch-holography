# How far must the two receivers look for volume?

Receivers 0 and 319 compare the same open intervals of active commitments in Unison Spindle and its Loom control. [PR #1407](https://github.com/FloatingPragma/observer-patch-holography/pull/1407) supplies the [question and clock test](MIXTURES.md) and [counting conventions](PAIRS.md). Test the case of one gain for each combination of centre, sender and channel. The final law remains open.

Base `b7e5c8b117a2d21c98536f1bf488f1b147a57f39`. The external exploratory script `oph_spindle_volume_locality_pilot.py` has SHA-256 `063dd0afdd4493cc7a7b7e9757966565e60827ba30e1957e2494761ab0739920`. The partitions, radii, proposed bounds, transitions and numerical examples below come from prior exploration. This plan fixes their reproduction and the independent checks. None of those values is a prospective prediction.

## 1 · Substrate

Verify both manifest hashes and every active digest against [the pinned deliveries](measured.json). Check both inboxes, all files and the common reciprocal parents with self imports through the last active write. Require 165, 87, 66 and 44 writes on L2-6093, 7093, 8093 and 9093 respectively in each law. Require version $1+mk$ for every comparison. Use the delivered graph and check its labelled neighbours against Level 2. Levels 1 and 3 supply graph controls alone. Count the shared layout once.

## 2a · Observer measurements

At each centre read versions $1,1+k,\ldots,1+mk$ and compare each successive interval with the whole. Count events, same-home pairs and first arrivals by sender. Include both ends of a pair strictly inside. Exclude self arrivals and divide by the entire sender shell before restricting the region. Sum by centre and by sender and check both against the existing calculation at 8, 10, 20 and 40 gaps.

## 2b · Shared evidence

Allow arbitrary correlated nonnegative real gains chosen with the complete record and fixed across these readings. Require positive short and long volumes, positive durations with the whole at least their sum, and one positive scale per centre within one sixth of the fourth-power target. Test the necessary short to long ratio ceiling $7/(5m^4)$.

* On versions 1 to 41 test $(m,k,R)=(5,8,3),(4,10,3),(2,20,6)$ separately. Recompute the minima in each ball by channel and the implied weighted long volume beyond it. Candidate minima are $3/595,2/119,18/203$ and candidate shares are $1042/1875,1727/2560,19/1440$. Seek equality at each centre with two local pair gains, long volume one, unit short durations and scale $6/(5m^4)$.
* For two halves prove a lower bound using eccentricity and diameter and check its monotonicity. On L2-6093 of each law test $k=71,72,75,76,78,79,82$. For eccentricities 21, 22 and 23 check 200, 60 and 60 centres respectively. Test farthest local pairs at 71, 75 and 78 respectively by intersecting the allowed scales for unit halves. Test exclusion one step later in each group. Check centre 0, sender 208 and scale 455 at 78. At 82 check the proposed minimum $666/7021$ and error floor $3635/17677$. Make no claim of a first threshold across untested lengths.

Reject or narrow a claim on any contrary column, invalid witness, missing record or disagreement with direct propagation of parent sets and enumeration of sends. Check a small graph exhaustively, tight Level 2 examples and every eccentricity. Challenge the digest, reciprocity, open tips, self exclusion, shell weights and sender labels in memory. Reject negative gains, missing versions and zero short mass. Test the loss of stationarity under changing gains. Replay the original cubic control and test the single cubic example at 82 with scale 780. Keep contrary results without refitting. These tests leave other region rules, variable gains and physical geometry open.
