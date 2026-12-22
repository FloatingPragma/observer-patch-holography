# Four cyclic collectors on the level-202 cut

A prepared clear-sector orbital reached a second remote cell on all nine extended receiver arms. Each of the four cyclic areas supported a coherent return. A gateway cut and a which-path observation both erased the return fringe. On the ordinary endpoint-product service, the same preparation gave zero terminal orbital signal under the held settings. All four original singleton candidates fell short of the existing two-panel activity threshold. The archive establishes their initial sector marks, contact geometry and the settings read below. The orbital flight and circuits are new simulated observations with an independently prepared orbital, clear references and retained comparisons. [Archive observations](archive.json) · [Complete prepared observer banks](records.json) · [Initial enrollment](../collector-enrollment.json)

| Donor core row | Marked port | Extended receiver arms | Contacts in shortest circuit | Exact circuit contrast per start | Smallest 99% lower bound on two-receiver energy deficit |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 3,714,977 | 5 | 2 | 20 | $2^{-20}$ | 1.261834 |
| 6,298,743 | 10 | 3 | 18 | $2^{-18}$ | 0.820253 |
| 9,890,530 | 2 | 2 | 18 | $2^{-18}$ | 1.114683 |
| 9,899,527 | 3 | 2 | 19 | $2^{-19}$ | 1.667205 |

Core rows are zero-based. The archive receipt includes the full native addresses. Energy bounds are rounded down in radians per declared two-contact exposure. The three extended arms of row 6,298,743 contribute all three receiver pairs.

## Compared observations

The route from each clear donor outlet ends at the first port reached across a second gateway. The circuit within each cyclic receiver closes through an actual intercell gateway. Route choice uses the certified wiring and initial sector records. Contact $j$ uses the booked contrast from sweep $10+35j$, with $j$ starting at zero. We read 169 timed, ETag-pinned 33-byte archive spans and required each gateway's reciprocal bank readings to agree. The experiment uses the archived contrast settings in chronological order. The retained sign outcomes come from the prepared experiment. [Contact addresses, owner rows, sweeps and observed sign bytes](archive.json) · [Selection and acquisition](archive.py)

At each port a host is prepared in one clear orbital. One selected port also supports an orthogonal orbital in the same triplet. After the positive sign of the retained SWAP comparison, orbital amplitudes at the two ports average. The retained negative sign is followed by the recorded seam turn. A calibrated co-rotated analyzer reads that outcome on the same terminal orbital. The program verifies both effects against the native two-port operators. In the outward comparison we count only histories with positive signs before the final contact. Those are comparison outcomes on the retained copies. Only the history transferring the orbital at every contact reaches the terminal there. Each final sign and orbital arrival has probability $4^{-d}$ for $d$ contacts. The combined probability is (1/128) for four contacts and (1/512) for five. The source-off, cut-gateway and ordinary fixed-setting product controls yield zero. [Retained comparison and ordinary delivery tests](measure.py) · [Native service](../../../../../SPEC.md)

In a circuit, the orbital can contribute to the terminal count by staying at the launch port or transferring around the circuit. The final positive sign adds their amplitudes. The final negative sign subtracts them. The circuit contrast is the difference between the two joint rates for the final sign and the orbital reading. This is unconditional per start, including all earlier refused histories. The program computes both branch probabilities with exact rational arithmetic, then samples the complete law in two simulated laboratories. Each arm uses $2^{52}$ virtual starts, sampled by a multinomial draw. Every coherent contrast has a strictly positive simultaneous 99% interval. The cut and which-path controls have exact zero contrasts with intervals containing zero. A missing positive contrast or a nonzero controlled contrast would reject this account of the two routes on that circuit. [Exact recurrence, falsifiers and observer counts](measure.py) · [Complete results](records.json)

The two terminal ports publish their sector readings on the same prepared orbital arrivals. Every retained comparison and native turn preserves an all-clear sector word. The exact sector restriction therefore gives zero signed sector transfer on every prepared orbital arrival. An opposite-sector standard at the terminal comparator registers a transfer with probability (1/2), with the signed direction reversing when the starting side reverses. The same-sector restriction is a finite statement about this sector-current instrument. Identifying this with the physical electromagnetic current of an emitted particle requires its own attachment to the source and receiver. [Joint orbital and tag records](records.json) · [Related finite current attachment](../../../../row_09/current_attachment/README.md)

## Energy test and its domain

The marked donor and each remote arrival port independently time a two-contact reference word. Each word uses the lexicographically first two incident internal seams at archive sweeps 899 and 1,000. The two phase analyzers resolve the one-step positive eigenphase of this composed native rotation in the enrolled triplet. Each simulated analyzer bank has $2^{36}$ starts. Each word has adjacent spacings $g$ in its three-rung reference. With the lowest reference line aligned across the ports, the maximum downward donor change is twice its marked-triplet spacing. Two independent positive receiver quanta require at least the sum of their clear-triplet spacings. Each of the six resulting deficits is positive at simultaneous 99% coverage across the phase banks. The smallest lower bound is (0.8202532) radians per composed exposure. Under a common exposure ruler, aligned grounds, additive levels and zero apparatus work, energy conservation excludes that two-quantum assignment on these six comparisons. No work meter was applied during the prepared flight. A collectively bound line, a different clock calibration and a preparation that supplies work are outside that exclusion. [Composed phase and deficit records](records.json) · [Earlier controlled energy budget](../COMPOSED_CLOCK.md)

The returned orbital is an instrumented flight in one clear triplet. A neutral lepton identification still requires a gate that emits from the native donor, a coincident independently timed and charged-current calibrated receiver, and a propagation or flavour comparison on that same emission. The finite retained-spectrum studies require repeated registered comparison words and an independent phase read. This circuit test observes one round trip. Its fringe supplies a route comparison with a coherent return. [Retained dispersion premises](../../../../row_29/retained_dispersion/README.md) · [Independent neutral-family experiments](../../../../row_24/README.md#ow-10)

## Replay

From the RER root:

```sh
base=model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.lepton_search.four_collectors
.venv/bin/python -B -m "$base.measure"
.venv/bin/python -B -m "$base.archive" "$topology" "$sector_words" "$original_archive_uri"
```

The first command recomputes the observer banks from the deposited contact receipt. The second re-enrolls the targets and compares the sparse S3 reads with that receipt. Supply the exact topology NPZ and raw little-endian sector words described in the [simulation data catalog](../../../../../../../../docs/research/LSS202_DATA.md). The [archive reader](../../../../../../../experiments/mamenas_visser_formation/lss202_records/README.md) describes the pinned byte-range format. The second command requires read access to the existing S3 object.
