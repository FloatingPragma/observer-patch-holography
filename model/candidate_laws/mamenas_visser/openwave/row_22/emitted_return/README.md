# The emitted-source mark reverses phase and fails the cubic return

The triangle comparison on an archived mark gives opposite signed interference readings when the two itineraries are exchanged. The result uses the same neutral emission, launch tape and accepted mark as the earlier arrival experiment. Each resolved sign reversal also has a third-repeat visibility below one in the mark-only comparator. This excludes a threefold return of that calibrated relative turn on the tested preparation, even up to a common phase. [Protocol](DESIGN.md) · [Complete source, failure, calibration and detector counts](records.json.gz)

| Preparation | Resolved arm swaps out of all tested return words | Smallest lower bound on the third-repeat visibility deficit |
| --- | ---: | ---: |
| Nine level-13 donors, upper emission | 34 of 72 | 0.03828 |
| Same donors, conjugate filter | 31 of 72 | 0.01676 |
| Level-202 center at sweeps 48 and 1,000, upper emission | 8 of 16 | 0.06017 |
| Same center stops, conjugate filter | 7 of 16 | 0.06015 |

A resolved swap means both signed means exclude zero at both simulated stations with simultaneous 99% bounds across the tested families. A signed mean subtracts the minus frequency from the plus frequency among accepted returns. With the upper emission and return word $(+,+,-)$, the finite detector law at sweep 48 gives $Y=-0.007961$ in the forward comparison and $Y=+0.007961$ with swapped arms. It gives $-0.003396$ and $+0.003396$ at sweep 1,000. The two separately seeded count banks resolve those signs at both stops. The associated marked third-repeat pair $(X_3,Y_3)$ is $(-0.147751,-0.018313)$ at sweep 48 and $(0.929835,-0.007813)$ at sweep 1,000. The axial-source, launch-address-copy, zero-turn and path-label-copy controls give zero signed route mean in the computed law. The parked comparator and the inverse-pulse control give unit return. The supplied three-line standard gives a nonzero signed mean on one pulse and returns to $(1,0)$ on its third. [Acquisition and decoder](measure.py)

## Finite implication from the return records

Both arms have the same success probability $1/64$ conditional on the enrolled launch, for each specified return word. They return the mark to port 0 and swap the two supplied clear hosts. The source bank keeps each nonadmission. The return bank keeps the other launch sign and address combinations and the sign and occupation at the first failed return booking. The mark enters the new comparison directly from the original launch output, with its original clear outputs held apart and unread. Summing those outputs is the marginal of a local comparison. The acquisition checks that marginal two ways, using the three-port tensor map and a separate expansion over swap histories. The supplied return controller preserves a coherent path choice across the accepted bookings. [Retained instrument and move identity](../shared_route_record/README.md) · [Original arrival and held formation inputs](../../row_24/current_coincidence/README.md)

With $F$ and $R$ the forward and reverse marked turns, let $G=R^\dagger F$. On the matched full route, the three circular mark means times the three antisymmetric coefficients of $G$ give the marked imaginary quadrature. Multiplying by the two real clear-host overlaps gives the full imaginary quadrature. Separate count banks for those components predict the full detector intervals. Exchanging the arms gives the adjoint comparison, which reverses the sign. The supplied home comparator checks the product $R^\dagger F$ using the independently calibrated antipodal bookings and repeats that product while keeping the same mark. [Reversed and inverse bookings](../closed_route/README.md)

If the marked operation came from an order-three action on that preparation, its third repeat would give the parked reading $(1,0)$. If the third repeat were a common phase, the quadrature magnitude would be one. This follows by comparing the amplitude of the third repeat with the parked arm of unit amplitude on each admitted component. The recorded bounds exclude both predictions on the resolved words. The cube in this experiment repeats the marked relative pulse at the home reader. The inference applies to that operation and those preparations. Establishing confinement still requires identifying two colour endpoints and comparing relaxed separation work against a calibrated physical ruler on the same pair. [Finite cyclic-sector implication](../../../../../../Lean/Screen/HolonomyInterference.lean) · [OpenWave confinement criterion](https://github.com/openwave-labs/openwave/blob/main/MODELS.md#simplest-test-per-criterion)

## Replay

Run from the RER root with the authenticated level-202 center export and original pilot topology. The level-13 inputs are the deposited formation accessions. The level-202 replay checks every detector bit in the 1,000-sweep center archive. The two simulated count banks are draws from the computed instrument probabilities.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_22.emitted_return.measure \
  "$LONG/center.records.json" "$PILOT/pilot.topology.npz"
~~~
