# A paid report transfers Y's clock to O's journal

**O can predict the entry on which it will receive Y's report.** On the Level 202 fork, Y triggers a report from the arrival of its own 17th through 22nd F pilot marks. The six O dates learned from each long-flight preparation predicted **144 of 144 held dates** across the reverse, short and withheld preparations. Moving the trigger from F17 to F22 moved the report later by 15 to 20 O journal entries, depending on source and funding. An equal clock rate was unnecessary.

The observation is an acknowledged reading on two named clocks (2a, 2b). Y counts F's actual payments. O counts every entry in its own book. Each requested date uses a fresh continuation of the same opening, so intervening reports cannot steer the experiment. At the selected count, the lab forks the ordinary history, marks Y's outgoing report with the same five bits on every preparation, and funds four units at Y. Y can then make a complete three-door turn. O, F and P record the three matching payments. The laboratory holds other issues during the report. A second continuation applies the same mark and offers zero units. O hears all 192 funded reports and hears 12 of the 192 unfunded controls. The reader checks each issue against its actual recipient, door and payload. Both collar widths give identical reports. [Native runs](acquire.py) · [Report records](pilot-reports.json.gz)

## Which rate transfers?

The six numbers in each row are O's entry numbers for reports triggered at Y's F17, F18, F19, F20, F21 and F22. Use the row matching the guide, source and funding. Each row was repeated under three held preparation controls.

| Guide | Source | Funding | O's six receipt dates | Mean O entries per Y pilot interval |
| --- | --- | --- | --- | ---: |
| Bypass | Vacant | 222 | 58, 61, 64, 67, 70, 73 | 3 |
| Bypass | Occupied | 222 | 63, 66, 69, 72, 75, 79 | 16/5 |
| Bypass | Vacant | 233 | 68, 73, 77, 80, 84, 88 | 4 |
| Bypass | Occupied | 233 | 75, 79, 82, 86, 90, 93 | 18/5 |
| Ring | Vacant | 222 | 57, 60, 63, 66, 69, 73 | 16/5 |
| Ring | Occupied | 222 | 64, 67, 70, 73, 76, 80 | 16/5 |
| Ring | Vacant | 233 | 68, 72, 76, 79, 83, 87 | 19/5 |
| Ring | Occupied | 233 | 76, 80, 83, 87, 91, 94 | 18/5 |

The mean is the difference in report dates divided by five. A linear conversion fixed by F17 and F22 predicts only **six of the 32** interior report dates exactly across the eight rows. All 32 fall within one O entry of the interpolation, and the largest difference is exactly one entry. The six-mark table supplies the tested conversion. It applies to this report protocol on these preparations. [Independent reading and transfer test](read.py)

## When did the initiating Y mark occur on O's clock?

The [earlier calibration](../README.md) identified F22 with 222 funding and F17 with 233. O already has a real outgoing payment to Y in the causal past of each selected mark. Funding a return from the mark now supplies the other end. At these selected bypass marks O receives nothing in any of the sixteen no-grant controls.

| Funding, source | O's last causal issue before Y's mark | Previous upper date in O's book | O's new signed return | Measured enclosing interval |
| --- | ---: | ---: | ---: | ---: |
| 222, vacant | 68 | 73 | 73 | 5 O ticks |
| 222, occupied | 73 | 112 | 79 | 6 O ticks |
| 233, vacant | 63 | 68 | 68 | 5 O ticks |
| 233, occupied | 68 | 104 | 75 | 7 O ticks |

Now compare each date with the preceding K21 or K16 pilot in O's own book. On the vacant bypass the return is always **three O ticks** after that reference. On the occupied bypass it arrives **seven** ticks later under 222 funding or **eight** under 233. The occupied-minus-vacant differences in the returned dates are therefore exactly **+4 and +5 O ticks**. These two-way comparisons include the reflector service.

The initiating mark is strictly inside its enclosing interval. With O's entries numbered at unit spacing, its phase relative to K21 or K16 is between −2 and 3 ticks vacant, between 1 and 7 ticks occupied under 222, and between 1 and 8 occupied under 233. Thus the occupied-minus-vacant **initiating phase** belongs to the sharp open intervals **(−2,9)** and **(−2,10)** O ticks. In units of the preceding completed K period on each preparation, these are (−2/3,3) and (−1/2,5/2). The preceding periods measured exactly three and four O ticks respectively. This normalization uses only K events that had already been recorded.

To see why every interior phase is possible, keep the dates of O's own entries fixed. An event elsewhere can be placed anywhere after its latest O ancestor and before its earliest O descendant. On a finite partially ordered history all remaining entries can be placed in order between those fixed dates. The checker constructs alternative strict datings on the same signed books, including one with zero source drift. Tighter timing of Y's initiating mark would require a closer two-sided signed comparison, or an independently measured constraint on the separation between Y's mark and O's receipt. The current results give a calibrated report time and a bounded initiating time. They leave continuous propagation time and a straight F–O distance unresolved.

From this directory, run `python3 -IBS read.py` to read the archive. In the repository's simulation environment run `python -IB acquire.py` and `python -IB acquire.py --wide` for the two native reproductions.
