# When can charge distinguish a colour sign?

**The symmetric and alternating colour sectors are preserved. Either permits a unit charge to separate.** For a sharp initial charge pattern, no terminal charge measurement in the first seven counts can distinguish the signs on this guide. A repeated contact can expose the difference. A sign comparison that gives an exact velocity for four neutral uppers already fails on the first layer of a quartet with zero total charge.

[Wider launch and source](README.md) · [Predictions](parity.json) · [Calculation](parity.py) · [Independent checks](test_parity.py) · [Sign velocity](../transfer/shell.md) · [Release rule](../../SPEC.md#the-local-comparison)

## Why the first sweep is insensitive

Use any fixed priority order on a path with every edge visited once. Keep one each of singles 1, 2, 3 and 5 with vacancies elsewhere, zero exterior and the signed prefix readings in thirds. Global permutations of the three positive names commute with the electric price and every full exchange. Therefore a launch symmetric under renaming stays symmetric, and a launch alternating under renaming stays alternating. A sharp assignment's permutation parity need not stay fixed.

Fix the initial charge at each site. Allow any coherent amplitudes on the six positive assignments. For an arbitrary terminal charge pattern compare every left prefix with its initial value. Only the edge across that cut can change that sum. Since the edge fires at most once, its change equals the whole transfer. In visit order this determines uniquely whether any pair of different charges exchanged. Equal positive charges can still exchange names, but that gate acts unitarily within the assignment space. Every move of different charges carries a scalar independent of the names and a reversible relabelling of assignments. Consequently the amplitude map to each terminal charge pattern is zero or a scalar times a unitary. Its probability is independent of the entire initial colour vector. The same holds for a mixture of sharp patterns. Coherently superposed initial positions as in the [wider launch](README.md) fall outside this condition.

There is no nonconstant conserved function of the sharp charge pattern over a full sweep, even within either sign sector. Every neighbouring exchange of different charges has a nonzero matrix element between the two patterns. Choose just that exchange and leave other unequal charges in place. The unique charge path prevents cancellation. Indeed for g = π/4 and difference k of squared link readings,

    w = √(g² + (k/216)²),     p(k) = (g sin(w)/w)².

Here |k| ≤ 9, so both moving and staying have positive probability. Equal-charge contacts multiply either sign sector by a phase. If a diagonal reading f commutes with the sweep U, then (f(y)−f(x)) U[y,x] = 0. Neighbouring changes connect every charge arrangement, forcing f constant. This excludes a universal charge parity or spacing rule of that form. It leaves coherent invariants and restrictions on specially prepared modes open.

## Actual matched counts

Take [guide](../slice202/guide.json) indices 46–51 in order, holders 1372047368, 1372047371, 1372047369, 1372047374, 1372047362 and 1372047363. The [manifest and guide hashes](README.md#a-measurement-on-the-guide) are repeated in the receipt. These are calculated releases with the archived priorities. Occupy 47–50, lower at 48, with the six positive assignments equally weighted or signed by permutation parity. All contacts remain enrolled, on matched continuing counts from release. At each stop on fresh copies compare every charge report. A unit cut has net +1 in at most seven consecutive sites. A guarded cut also has at least one vacancy separating the lower from the positives. Adjacent means all four consecutive.

The first matching starts at 46, 48 and 50 on the occupied support. The middle pair leaves the lower on 48 or 49. At count two it can cross the outer positive on its side only if that positive stayed at the previous count. On either side this gives exactly (1−p(1)) p(8) = .24988258 for a unit cut, from zero at release. An exterior lower instead opens a vacancy guard with probability p(9) = .499698… at count one.

| Count | Unit, symmetric | Unit, alternating | Guarded, symmetric / alternating | Adjacent, symmetric | Adjacent, alternating |
|---:|---:|---:|---:|---:|---:|
| 2 | .249883 | .249883 | 0 | .250004 | .250004 |
| 7 | .249883 | .249883 | 0 | .250004 | .250004 |
| 8 | .310397 | .310397 | .140489 | .064603 | .012403 |
| 9 | .369192 | .265953 | .129818 / .112558 | .072676 | .013952 |

Count eight is the earliest charge discrimination for this sharp launch. Absolute errors below .025 per adjacency frequency resolve it. At count nine ±.05 per unit-cut probability suffices. No filtering on separation or intermediate measurement occurs. At fourteen counts the entire support still lies in 43–55.

## Does the neutral sign velocity transfer?

Repeat the [two sign tests](../../research/tie_price/README.md#the-comparison) on each triple with its active edge first. On fresh copies use twice the odd exchange probability on that edge plus four times the odd probability on the other after the **diagnostic** half exchange T = (I+iS)/(1+i). These calibrated comparisons include the link change. Equivalently use the expanded product of full exchanges in the linked derivation. The actual intervening free layer retains its electric term.

Sum the right and left densities R and L, weighting each at its middle site for their shared centroid X relative to 48.5. The first matching agrees exactly on this input with an alternating layer extended through empty sites. At its output reassess the banks on the opposite stagger. Two empty guards at both ends of the six sites suffice for every nonzero triple. This is a single-layer test without changing the order of any occupied contact.

With the lower first at 47, the neutral formula predicts X′ = X + (R−L)/(R+L).

| Colour preparation | Initial R, L | Final R, L | Predicted X′ | Actual X′ |
|---|---|---|---:|---:|
| Symmetric | 5, 6 | 4.942502, 5.940492 | −.318182 | −.304407 |
| Alternating | 11, 10 | 10.942468, 9.940507 | .166667 | .176560 |

The calibrated sign sums themselves discriminate the failure at ±.02 per sum. Suppressing the electric term during flight as a diagnostic restores both predictions to numerical precision. Four neutral uppers under the actual rule give R = L = 4 and X = 0 throughout this comparison. Thus zero total charge does not supply the equal-price hypothesis of the neutral proof. No charged-group inertia or velocity follows from this reader alone.

The receipt lists symmetric then alternating, with lower ranks first to last in each. Variation is total variation of the complete terminal charge distributions across signs. Tests independently exponentiate all 360 words on six sites, check every first-sweep charge block, evaluate the expanded density on the guarded output and compare full-label flight with the reduced calculation through count nine. Values use double precision. Replay from the repository root.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.charged_bound
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m "$m.parity"
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_parity"
~~~
