# OW-02 · The price of a witnessed job

$$
n_i=\min(3,\max(0,s_i-1)),\qquad
p_X=\min\{b : M\to W,\ K\to W,\ W\to D\},\qquad
E_X=511\,\mathrm{keV}\,\frac{p_0-p_X}{p_0-p_A}.
$$

$X$ is the blank, A, B or both. The minimum is over legal continuations after both fixed probes clear, with $b$ extra units anywhere plus one closing grant at K. W must record exactly two incoming tickets, from M then K, followed by one issue to D. D must confirm that ticket. Count from the probes, including an M receipt that arrives before bidding. W's clock counts local receipts. $s_i$ is the holding and $n_i$ the issue count. If A saves no grant the calibration fails.

| Term | Source |
| --- | --- |
| $s_i,n_i$, door, priority and receipts | [advance](https://github.com/FloatingPragma/observer-patch-holography/blob/a041f65db02afca7be51b2c7f982ee832e21617f/model/candidate_laws/level_indexed_repair/service.c#L79-L116) and [pay](https://github.com/FloatingPragma/observer-patch-holography/blob/a041f65db02afca7be51b2c7f982ee832e21617f/model/candidate_laws/level_indexed_repair/openwave/anchor_test/collision.py#L19-L55) |
| Preparation $X$ | [opening](https://github.com/FloatingPragma/observer-patch-holography/blob/a041f65db02afca7be51b2c7f982ee832e21617f/model/candidate_laws/level_indexed_repair/experiments/particle_identification/energy/rest_pair/acquire.py#L41-L82) and [experiment](https://github.com/FloatingPragma/observer-patch-holography/blob/a041f65db02afca7be51b2c7f982ee832e21617f/model/candidate_laws/level_indexed_repair/openwave/anchor_test/collision.py#L101-L182) |
| Test at W, D and least successful bid | [purchase, audit_job](https://github.com/FloatingPragma/observer-patch-holography/blob/a041f65db02afca7be51b2c7f982ee832e21617f/model/candidate_laws/level_indexed_repair/openwave/anchor_test/collision.py#L57-L100) and [ordinary_and_controls](https://github.com/FloatingPragma/observer-patch-holography/blob/a041f65db02afca7be51b2c7f982ee832e21617f/model/candidate_laws/level_indexed_repair/openwave/anchor_test/JobPrice.lean#L106) |
| Common endpoint and forced additional payments | [prefix, obstruction, check](https://github.com/FloatingPragma/observer-patch-holography/blob/a041f65db02afca7be51b2c7f982ee832e21617f/model/candidate_laws/level_indexed_repair/openwave/anchor_test/restoration.py#L38-L109) |

## Bound before the price comparison

After clearance, every occupied working station holds one and can never fall below one. Success leaves M, W and D occupied. If the first two start the bidding with $m,w$ units, D starts empty, and $r$ other previously empty stations must fill, then $b+1\ge 3-m-w+r$. This is a bound on external funding before any restoration requirement. It is independent of the place or timing of those extra grants. [Retention and the bound](https://github.com/FloatingPragma/observer-patch-holography/blob/a041f65db02afca7be51b2c7f982ee832e21617f/model/candidate_laws/level_indexed_repair/openwave/anchor_test/JobPrice.lean#L20-L86) use balance of tickets plus paid admissions with any nonnegative collection loss.

| Rule | Post-probe $(m,w)$ for blank, A, B, pair | Required additional vacancy on pair | Minimum bids | Savings of the pair in single units |
| --- | --- | --- | --- | --- |
| Ordinary | 00, 10, 10, 11 | 0 | 2, 1, 1, 0 | 2 |
| Backward on vacancy | 00, 10, 10, 10 | 0 | 2, 1, 1, 1 | 1 |
| Forward on vacancy | 00, 10, 10, 10 | 1 | 2, 1, 1, 2 | 0 |

In the last case the occupied meter must first pay its occupied neighbour, which must pay a vacant station by clearance. [The first-recipient proof](https://github.com/FloatingPragma/observer-patch-holography/blob/a041f65db02afca7be51b2c7f982ee832e21617f/model/candidate_laws/level_indexed_repair/openwave/anchor_test/JobPrice.lean#L52-L104) prevents an intervening redirection. All bounds are attained by ordinary bids at M. No assumption of additive capture values enters. The pair replaces 1,022 keV of equivalent work after the single A calibration. On the ordinary rule a complete restoration is possible. On both controls [a required ticket would fill a vacancy in the target](https://github.com/FloatingPragma/observer-patch-holography/blob/a041f65db02afca7be51b2c7f982ee832e21617f/model/candidate_laws/level_indexed_repair/openwave/anchor_test/RESTORATION.md). The finite prefix argument is checked in Python, separately from the Lean lower bound.

These are exact historical observations and the reproduction targets at both receipt priorities. The native apertures of three and five give identical recorded outcomes. No convergence or noise claim outside them. [Detector record](https://github.com/FloatingPragma/observer-patch-holography/blob/a041f65db02afca7be51b2c7f982ee832e21617f/model/candidate_laws/level_indexed_repair/experiments/particle_identification/energy/rest_pair/README.md) · [Proof](https://github.com/FloatingPragma/observer-patch-holography/blob/a041f65db02afca7be51b2c7f982ee832e21617f/model/candidate_laws/level_indexed_repair/openwave/anchor_test/JobPrice.lean) · [Control data](OUTPUT.txt) · [Offline replay](check.py)

**Scope**: Anchored recoverable work for a specific preparation and paid output on a finite Level 202 region. The test supplies its apparatus, assumed work calibration and launch. It leaves open an electron identification, inertial mass and the independent physical selection of the prepared localized state.
