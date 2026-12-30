# Can the measured source and both possible flights share one 3D map?

X times a freely issued payment that passes Y and reaches F on the formed-source preparation or O on the controls. Five stations, including the independently examined source C, bought ranges on copies at that same landing. We then asked C’s neighbours to buy their ranges too. Five stations fit both a spherical and a hyperbolic 3D map exactly. **Each map misses the distances the neighbours actually report.** A flat map can describe the larger survey if its work-to-length calibration has enough freedom. The allowable calibration is itself a physical premise. [Enrolled comparison](PLAN.md) · [Original timed flight](../README.md)

### How much freedom does a flat map need?

A percentage here is the maximum relative change allowed on each length after choosing a common unit. For example, a 10% allowance lets a length priced at one range from 0.90 to 1.10. It is a sensitivity calculation. No 10% or 16% physical accuracy has been measured. The table uses the separate 192-grant purchases on the 18-contact collar.

| Observer comparison | X = …788043 | X = 12 |
|---|---:|---:|
| First tolerance admitting a flat 3D map for X, Y, O, F and C | 8.49–8.50% | 8.00–8.01% |
| First tolerance admitting F and C on opposite sides of the X,Y,O plane | Above 10% | 9.35–9.36% |
| Necessary tolerance for the **full** survey, from X,O,F and two held neighbours | Above 10.42% | Above 10.62% |
| Sufficient tolerance for the **full** survey, from explicit 3D coordinates | 16.00% for eight stations | 15.96% for seven stations |

At the first launcher, every compatible **five-station** flat map within 10% puts F on C’s side of the plane. The formed flight therefore has a positive change in velocity along that normal for every positive assignment of travel times. Either side is possible at launcher 12. Neither model extends flatly to all the held stations within the same 10%. The [example coordinates](coordinates.json) in millionths of a work length came from a numerical fit to the 96-grant purchases at each launcher. Exact arithmetic checks their errors on all doses. They supply upper bounds and illustrate why a modest calibration change can matter. The lower and upper bounds on the full survey leave a gap. [Range and coordinate checks](read.py) · [Side-of-plane check](sides.py)

### Could a curved map predict the next range?

With 192 grants the five training stations give one spherical and one hyperbolic 3D fit at each launcher. For each fit we supplied the first held neighbour’s measured ranges to Y, X and O. Reflection about the plane of these three landmarks gives two possible distances to F. **Observer 2** was the first held neighbour in both laboratories. Here are its two predictions and its actual measured distance to F, in work lengths.

| Launcher | Predicted on spherical map | Predicted on hyperbolic map | Measured |
|---|---|---|---:|
| …788043 | 0.589827 or 0.815612 | 1.096461 or 1.413894 | 1.100032 |
| 12 | 0.230592 or 0.974856 | 1.140217 or 1.209128 | 1.130388 |

The other enrolled neighbours also disagree with both predictions at all three doses. These exclusions concern treating the work prices as exact shortest distances in a common region of Euclidean, spherical or hyperbolic 3-space. A variable-curvature description, dynamics during the survey, nontrivial global identifications and an independently calibrated conversion from work to proper length remain possible. A separate question is whether the source causes free fall. An intervention at C changes motion through identified intermediate payments. [Causal source test](../../approach/guide_control/after_source/README.md)

### Evidence and finite checks

- The native acquisition replays all three original openings, launches, reports, budgets and the first five buyer books. Each new buyer purchases from the actual landing on a separate copy. The reader pairs both ends of each interior payment, checks clock-deposit retirements and verifies common gross door totals across the three source arms. The narrow collar loses up to three units on some 192-grant purchases. The wide collar loses none. The local prices used here agree across collars. [Ordinary purchases](books.json.gz) · [192-grant purchases](held.json.gz)
- For flat space, the four vectors from Y to X, O, F and C need a positive semidefinite Gram matrix of rank at most three. Its entries depend linearly on the ten squared lengths. If it is positive definite at all 1,024 corners of an allowed range box, every interior Gram is positive definite too. At the first failing tolerance an explicit segment from the nominal Gram to a failing corner crosses a singular positive semidefinite matrix, giving a realizable flat map. The signed check projects F and C perpendicular to YX and YO. To exclude a chosen side, check at every corner that every nonzero combination of the two appropriately signed residual vectors with nonnegative coefficients has positive squared norm. Minimizing over the in-plane component expresses each squared norm as an infimum of affine functions of the Gram entries. The corner test therefore covers the entire box.
- For curved space, with curvature magnitude $k^2$, the cosine or hyperbolic cosine of $k$ times each distance is a Gram entry in a four-coordinate model. Five points require zero determinant with the appropriate signature. The reader uses ball arithmetic to cover every admissible $k$, checks signatures and isolates the roots. For spheres, shortest lengths give an upper limit of $\pi/d_{\max}$. On the unbounded hyperbolic branch the positive leading term of an explicitly bounded four-point determinant eventually violates the hyperboloid signature. All held range comparisons include the uncertainty in the root. Known spherical and hyperbolic charts pass the same fit and held test. Moving their held range by 0.01 is detected. [Curvature certificate](curvature.py) · [Positive and perturbed controls](controls.py) · [Distance-matrix construction, §3](https://www.cs.huji.ac.il/w~werman/Papers/cmds.pdf#page=4)

Run `python -IBS read.py` and `python -IBS sides.py`. In the reference simulator environment run `python -IB acquire.py` and `python -IB acquire.py --held`. The space-form proof and its positive controls run with python-flint using `python -IB curvature.py` and `python -IB controls.py`.
