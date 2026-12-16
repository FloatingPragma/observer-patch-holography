# Where can observers place the conserved exchange score?

**The immediate-departure relay ruler fails a pointwise interpretation of the conserved score.** In five continuing writes, more score appears through holder 3948 than was initially present through the next holder, 3942. The nearest possible origin of the excess, 2649, is 6.5 relay units away. The measurement involves overlapping triples. It shows why their assigned centres matter before converting a microscopic action into a stress or comparing its strength at different physical ranges.

[Receipt](clock_flux.json) · [Replay](clock_flux.py) · [Direct two-particle check](test_clock_flux.py)

## 2a · A held terminal reading

Use the [wide release](../row_26/wide_push.md), 22 cells, plus lower, width 1/80, N=960, and the supplied inverse preparation. Level 4, seed 2026120113, release 20261203-electric-seams-v1, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are simulated follow-ups on the compensated sector, where every electric phase is common. Use the [relay cuts](../row_26/relay_slice.md) at doubled labels 31+5t. The upcoming matching has left indices of parity t. All rates use fresh copies and the full launch including the blank component. There is no pilot or intermediate analyser on a continuing copy.

Let p be the odd exchange probability. In the prefixes tested here only letters 1 and 2 occur. For example, use one common uniformly random Pauli axis on those letters and compare the two names. Then p = 1 − 3 Pr(equal)/2 by the swap identity. For a charged pair elsewhere a coherent comparison including the flux writes would instead suffice.

Use the [ordered scores](../row_26/source_transport.md). At an interior holder record the active p plus twice the inactive p after advancing just that holder's active turn. This last comparison is available on another cut, since any subset of the next disjoint matching can advance together. At a wall take twice the exposed p. Let Cᵢ(t) be the sum of those positive q scores through slot i inclusive.

At an idle link i call the twice-weighted inactive terms on either side xᴸ and xᴿ. Each is nonnegative. The [swap identity](../calibration/INVARIANT.md#why-both-ends-matter) exchanges just these two terms on the next cut, leaving the other parts of the two scores in place. Hence Jᵢ=xᴸ−xᴿ crosses to the right. Active links carry zero J. This is a positive transport plan even for arbitrary inputs on this sector. It is the energy part of the [finite stress balance](../row_26/stress_balance.md), whose trace times π/8 summed over holders gives the angular duration derivative of the active exchange action. The total q and this derivative need not coincide.

Link 58 is active at t=4 and idle at 5. Predict
```
C₅₈(6) = C₅₉(4) − q₅₉(4) − J₅₈(5).
```

| First C₅₉ | q₅₉ | Leftward −J₅₈ | Predicted C₅₈ | Held C₅₈ |
|---:|---:|---:|---:|---:|
| .00002977662 | .00000750528 | .00002088372 | .00004315506 | .00004315506 |

The prediction uses the disjoint supports on the alternating cuts. The check runs the actual joint turns in priority order to each local appointment, including the inverse preparation and no terminal alignment. At these early cuts the lower remains outside all queried triples. Removing the incoming mark leaves both prefixes zero. At t=4, equal-length links 65 and 79 carry opposite currents −.00012230729 and +.00012230729. The positive excess at 58 survives absolute errors of .000006 on each prefix. If testing the forecast excess from local odd rates alone, simultaneous errors of .000001 per rate cost at most .000007. These are precision targets on expectations.

## 2b · Sharp localization cost on this clock convention

Take the [immediate-departure ruler](../row_26/priority_echo.md) with right waits dᵢ, positions Rᵢ=(5i+1−dᵢ)/2 and a speed limit of one ruler unit per write. The three holders 3948, 3942 and 2649 occupy slots 58–60. They record writes (19,19,17) and (24,24,22). The doubled clock offsets are (13,13,16). The nominal interval is five. Even assigning each reading to its last actual write with these offsets allows at most 5.5 between cuts.

Any positive, conserved assignment to holder positions obeying this speed limit must give C₅₈(6) ≤ C₅₉(4), since no score starting at slot 60 or beyond could arrive in time. The excess .00001337845 rejects this assignment even with arbitrary retiming inside the period. Changing a common positive energy unit cannot remove it.

On the **nominal cuts** alone, allow each qᵢ to be located within δ of its holder. The same inequality still holds if 6.5−2δ > 5. Thus δ ≥ .75. Conversely shift each position by (dᵢ−2.5)/2. This costs at most .75 and makes every gap 2.5. The positive transport plan above then fits every nominal half-step on every input. This bound allows a common spatial translation. If both endpoints are pinned to the relay positions, require a single ordered placement for all inputs and a speed limit on each nominal half-step. Every gap must be at most 2.5 since each idle face admits nonzero transfer, witnessed by a single sharp letter immediately left of the two holders, or immediately right at the left wall. The fixed total span of 497.5 forces every gap to equal 2.5, so the unique shifts are (dᵢ−1)/2.

This tests a localization and clock calibration. The q measurements already span neighbouring sites. No signal outruns its own measured front. The assumptions include a fixed ruler across releases, the assigned speed limit, and the interpretation of every positive q as a conserved localized amount. A different transport speed, a regional stress with no point localization, or a different ruler remains possible. The test supplies neither absolute energy nor a running interaction.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_23.clock_flux` at the repository root.
