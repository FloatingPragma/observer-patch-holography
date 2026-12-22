# Native marked excitation at the preparation cut

The observer records at level 13 identify marks at 185/1 and 1642/1 and the internal histories of their orbitals. The recorded preparations feed the two split returns along separate routes of 2 and 233 contacts. Retaining the full native comparison and reading both sectors moves the mark through explicitly prepared clear relays. The observer tapes preserve each issued contact, sign, stay, advance and stop. The ordinary output gives zero first-contact moves in both stations. Under retained comparison both marks reach their return addresses in 15,451 and 15,500 of 16,384 priming trials. The four held cuts request neither mark, A, B or both, with the same two marked registers available. The pair arrives in 14,616 and 14,627 trials. The unoffered and refused starts stay in the receipt. [Design](DESIGN.md) · [Formed stock](../singleton_removal/README.md) · [Complete detector records](records.json.gz)

At the held cut each station reads both adjacent lines of the marked-sector clock. The independently sampled quadrature estimates span 0.335935 to 0.336869 in inverse native exposure, with simultaneous 99% radii below 0.003957. Each direct energy reading compares a returned mark with a cold mark on that ladder. A separate receiver compares the same recorded preparation with two calibrated cold stores. Its full outcome gives both native comparison signs, the two store rungs and the rung left on the material. The native matched turns conserve the sum within every output bin. Cold and upper same-charge controls write exactly zero and two total rungs.

| Held load | Direct rung count, A | Direct rung count, B | Stores plus residual, A | Stores plus residual, B |
| --- | ---: | ---: | ---: | ---: |
| Blank | 0 | 0 | 0 | 0 |
| First only | 1.000507 | 0.998925 | 0.999481 | 1.000253 |
| Second only | 1.000607 | 0.999228 | 0.999039 | 0.999743 |
| Both | 2.001581 | 2.001227 | 1.999376 | 2.000304 |
| Connected comparison | 0.000466 | 0.003075 | 0.000856 | 0.000309 |

The simultaneous 99% counting radius for the connected comparison is below 0.022364 rung. Including the independent gap intervals gives a radius below 0.007624 in inverse native exposure units for each connected energy comparison. The two stores together receive about three quarters of a rung per raw arrival, with about one quarter on the remaining material. The exposure-calibrated result is one native marked-sector gap per returned charge above a cold charge, with two gaps for both returned charges. The two populated rails at opposite offsets are conjugates. A real orbital has equal weight on them, so its mean equals one rung above the lowest line. Every measured route turn is real and preserves that relation even on a stay. The gap enters as an independently clocked inverse exposure. Neither the mass of the electron nor a supplied reversible pair cost enters the count. [Finite implications](NativeCutCalorimetry.lean)

**Scope for OW-02.** The experiment measures native, recoverable excitation energy on authenticated marked material after the round trip. The relay preparation, cold receivers and held comparison are arranged instruments. The native rung energy subtracts the cold energy of the same charge. Therefore it does not determine the cold marked-to-clear energy. An arbitrary scalar on the booked charge branch leaves all the phase-insensitive records unchanged. The signed native field and reversible work across different occupations require an independent comparator to constrain that scalar. The split-return cycle establishes the work accounting such a comparator must supply. [Preparation and return accounting](../closed_return_cycle/README.md)

## Replay

From the repository root, with the formation experiment dependencies installed:

```sh
python -m model.candidate_laws.mamenas_visser.openwave.row_02.native_cut_calorimetry
```

Use `--archive PATH` to check the source words, sparse formation histories and reciprocal gateways against the USB formation archive. The native transport and detector banks are seeded draws of the matrix instrument on those authenticated preparations. Separate count banks receive the conditional arrival population. Run the finite check from `Lean/`.

```sh
lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_02/native_cut_calorimetry/NativeCutCalorimetry.lean
```
