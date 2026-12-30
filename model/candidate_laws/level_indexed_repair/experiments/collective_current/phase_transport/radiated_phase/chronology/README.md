# Date the arriving crest on one observer’s clock

**Observer 62751 can put the first and last detections of one crest on opposite sides of its fourth clock receipt. It writes ten successive entries between those outer detections, including its own detection.** This dates the passage using comparisons the three observers can actually make. The experiment also tests a clock delayed at the source and a blank with the same initial stock. [Prepared pulse](../README.md) · [Local tickets](books.json.gz) · [Finite reader](read.py)

A receiver identifies a crest when its three neighbours have all paid and its next issue closes that intake. In the immediate launch, observers 64157, 62751 and 62737 identify it at their respective ticks 2, 4 and 6. Here the middle observer keeps a single clock register throughout. Its tick is a receipt from 62748. It asks which of its ticks provably precede and follow each detection. The supporting paths use only the order of words in a local book and the correspondence of an issue to the next receipt on that same directed door.

| Crest confirmed at | After middle tick | Before middle tick |
| --- | ---: | ---: |
| 64157 | 1 | 4 |
| 62751 | 4 | 5 |
| 62737 | 4 | 7 |

Each of the middle observer’s words **17 through 26**, numbered from one, follows the first crest and precedes the third. Those ten words include the middle crest at word 22. For example, after the first confirmation, paid tickets pass from 64157 to 64132, to 62723, to 62744 and to the middle observer. From the middle confirmation another paid path passes through 62748, 62739 and 62742 to the final observer. Both original preparation receipts at 65180 precede the first confirmation. Waiting one source tick shifts every endpoint of the table one middle tick. The ten middle entries then occupy positions 23 through 32. These bounds allow unequal clock rates at the three receivers. Neither the four-tick difference of the two receivers’ clock labels nor the ten ledger entries gives a calibrated duration in seconds.

The matched blank gives the same clock brackets for the three enrolled appointments, yet all read zero. In these books five middle entries can be placed between the outer appointments. This control shows why agreement on event order alone cannot identify the signal. For the two negative lobes at the ends, the outer confirmations also have a paid path between them. The archived panel supplies no path through the *middle trough confirmation* linking all three troughs in order. Its closure need not accompany the part of the disturbance that a subsequent station records. An independent [one-payment intervention](../capture_work/README.md) tests which job at the middle station the onward signal depends on.

The [paired trough comparison](troughs/README.md) rules out hidden detours for these early cuts. Delaying the source by one of its own marks gives the same two clock-payer receipts a signed path between them.

## Reproduction

The [acquisition](acquire.py) records 460 working registers within 17 contacts of the source, on four openings with the same 44-contact material preparation. The reader checks the source and detector records against the parent archive. On each retained internal door it pairs *every* issue with the destination receipt in ordinal order and checks the payload. It follows directed paths in this finite set of records. A path certifies precedence on the enrolled execution. Missing paths in this archive leave open additional comparisons via other observers.

Run `python3 -IBS read.py` for the published books and `python3 -B acquire.py` in the native environment to regenerate them byte for byte.
