# What does one fresh payment reveal after the flight clears?

Station 68 sends a fresh unit to **99** after the original flight. When station 72 adds a unit during that flight, 68 sends the same fresh probe to **97** instead. The unit added at 72 never funded a debit at 68. The observed change follows the one additional payment through 68 in the comparison of the two flights. Station 99 gives a control: it made three additional payments and its fresh probe still goes to 68. [Signed probes on the bounded Level 202 flight](patch-probes.json)

Start from the complete native settlement of the bounded seed-1499 patch. The fifteenth release from 0 reaches station 49 on ticket (72, 2, 581). At that cut either withhold the additional unit or grant it to 72. Let both arms clear to one resident and no spendable stock per working register. After clearance, release one fresh unit at a selected site on a separate copy of each arm. Each recipient independently identifies the payer’s ticket on its own clock. All four packets carried mask 31. [Original funding and routes](FLIGHT.md) · [Cold reacquisition and selection](patch_probe.py)

| Station receiving the fresh grant | Earlier grant at 72 | Fresh issue, local entry and credit | Side and ordinal | First recipient, local entry and credit |
| --- | --- | --- | --- | --- |
| 99 | Withheld | 3,856 at credit 1,926 | 1, ordinal 644 | 68, entry 3,788 at credit 1,893 |
| 99 | Admitted | 3,862 at credit 1,929 | 1, ordinal 645 | 68, entry 3,790 at credit 1,894 |
| 68 | Withheld | 3,788 at credit 1,892 | 2, ordinal 632 | 99, entry 3,856 at credit 1,927 |
| 68 | Admitted | 3,790 at credit 1,893 | 0, ordinal 633 | 97, entry 3,660 at credit 1,829 |

Each extra debit advances a payer’s ready side once modulo three. Before opening any probe, we identified additional tickets from their issuing door ordinals in the two existing flight books. We excluded the two funding sites and required both predicted first payees to be working receivers. Among complete turns we preferred one where the independently traced unit from 72 would predict a different side if available. Among incomplete turns we preferred a station where that unit never paid. We broke ties by the smallest positive excess and then by station number. This selected 99 (three extra debits) and 68 (one). In both cases the funded unit from 72 paid zero local debits. The baseline next side is the first additional ticket’s side in the exposed book, since every shared local issue uses the same earlier cyclic stack.

The **next door alone** reads the excess number of issues modulo three. At 99 the closing door agrees while the next ticket ordinal increases from 644 to 645 and the payer’s clock advances by three. Its full notebook distinguishes the histories. At 68 the changed payee distinguishes the two flights even with all ordinals and clock readings hidden. This measures memory in the cleared medium after a controlled intervention. No particle phase, carried energy or intrinsic charge is implied.

Run `python3 -I -B patch_probe.py` from this directory. It rebuilds the shared intervention cut from the ordinary public kernel, verifies both complete flight books against the archived exposures and replays the four post-clearance grants.
