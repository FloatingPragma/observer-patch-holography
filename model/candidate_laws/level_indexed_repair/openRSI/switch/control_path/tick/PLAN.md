# Can B supply the missing entropy with its own clock?

**2a and 2b · Before a longer release.** The [earlier comparison](../partitions/README.md) rules out every deterministic summary of the four last doors retaining B's door given the neighbours. Let B retain its last door and, only on its exit, a coarse reading of its cumulative receipt count $T_B$ at the same cut. The clock starts at zero at opening and includes priming. No issue advances it.

Take $\lfloor T_B/27\rfloor\bmod729$ and bin the residues consecutively in groups of sizes
$$
 128,128,64,64,64,64,64,32,32,32,16,16,8,8,2,2,2,1,1,1.
$$
I chose this grouping to supply $6\ln(3/2)$ nats on exit. The same grouping applies to both placements of D. I predict exact conditional entropy balance at fixed work area and volume on all six schedules with sufficient complete cycles. Moving a single phase from the first 128 to the second should break it. A different phase grouping can achieve the same entropy.

**Direct check.** Bounded Level 202, seed 1477, path 6–19–8–3–0–5, D at 10 attached to 3, ordinary priority. Use the [one-deposit apparatus][four] with 760,000 extra units at T. Check both service traversals. From A's entrance 82 take 729 full tours of 55, inclusive through entrance 40,176. B is 0. Expect 27 further B receipts at each corresponding cut after a tour, all 729 phases once per cut and the stated bins at every exit position. The shorter suffix with one fewer tour must fail full coverage. Distinguish this direct read from finite composition on driven openings. Supply of the reader and the proposed ruler remains explicit.

[four]: ../../../../experiments/tidal_shape/reply_area/four/README.md
