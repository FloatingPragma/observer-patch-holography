# How accurately can the two observers date a shared payment?

**2b · A retrospective check on the return experiment.** The same sixteen direct payments occur in the same order on both observers’ books in all ten exposures. Observer 45 first receives each enabled answer from 66 on ticket 656, then issues 646. Observer 66 receives that return one credit after sending 656. Both can identify every payment without ever comparing the numerical origins of their clocks.

If the observers try to represent these records on a common time axis, two interpretations give sharply different predictions. Let an entry at local credit c have a possible date anywhere in the interval from o + s c to o + s(c+w), with an independent origin o and positive unit s for each observer. The width w is in each observer’s own ticks. This is a proposed reconstruction. The installed modular reading itself is exact on its stated apparatus.

| Proposed dating of the 16 payments | Minimum w | Can it fit inside one tick? |
|---|---:|---|
| One common instant for both sides of each ticket | 15/11 ≈ 1.364 | No |
| Two events, receipt no earlier than issue | 14/31 ≈ 0.452 | Yes |

These minima allow ties. Strict propagation requires more than 14/31. Any larger width works for these sixteen payments alone. Add a sufficiently small positive multiple of each event’s rank in a forward ordering to the fitted dates. There is room inside every enlarged upper end. The matching local sequences give such an order by taking issue then receipt for each successive ticket. This is a construction of compatible dates, without assigning any physical duration to a rank.

## Five payments certify both lower bounds

| Origin, door, ordinal | Credit at 45 | Credit at 66 |
|---|---:|---:|
| 45, 0, 638 | 1911 | 1946 |
| 66, 2, 651 | 1918 | 1950 |
| 45, 0, 641 | 1920 | 1951 |
| 66, 2, 656 | 1934 | 1965 |
| 45, 0, 646 | 1935 | 1966 |

Call the two positive units a and b. Use the earliest possible send and latest possible receipt on 641. Pair it first with the reverse transfer 651, then with 656. Adding the two directional inequalities in each comparison cancels both origins. The results are

    (a+b) w ≥ 2a − b,       (a+b) w ≥ 14b − 14a.

Multiplying by 28 and 3 and adding gives 31w ≥ 14. For a single common instant, 638 and 646 must also allow the reverse inequalities even though 45 sent them. Pairing each with 641 gives

    (a+b) w ≥ 9a − 5b,      (a+b) w ≥ 15b − 15a.

Multipliers 15 and 7 give 22w ≥ 30. [Lean lower bounds](Windows.lean)

For sharpness, the [replay](windows.py) constructs dates for every payment, respecting local order. The [witnesses](windows.json) give each observer’s unit, the difference of origins and each shift above its lower endpoint in the same arbitrary units. The sixteenth payment completes the return. Both source settings and every control give identical dates.

**Scope.** This rules out dating the endpoints as one instant within a single tick under constant rates. Identifying a ticket for agreement or for counting an interval imposes no such condition. Variable rates and separate issue and receipt events remain possible. Neither the width nor the width difference measures gravitational delay. A physical reading would need an independent calibration and a source-dependent prediction. [Related intervention on a different preparation](../../../../../../../../cut_variance/shared_echo/README.md)

Run `python3 -I -S -B windows.py` on the [stored books](books.json.gz). [Source and detector experiment](README.md)
