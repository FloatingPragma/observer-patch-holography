# Two receipts at O span exactly 23 prefix ticks at K

On the [27-turn meter](../../return_pilot/README.md), O (…788060) records K's first and twenty-seventh payments. For each of these samples K (…788063) has both its own preceding issue and an actual subsequent return from O. The signed chain runs K issue → O receipt → O issue → K receipt. The return comes from O's operating motor. Each observer counts every received payment as a credit on its own clock.

On the vacant ring the two samples lie between K credits **2 and 3**, then **25 and 26**. On the occupied ring they lie between K credits **3 and 4**, then **26 and 27**. The numbers of K credits already received at the two samples therefore differ by **23** on both arms. If a continuous date can lie anywhere between consecutive K credits, the elapsed time has infimum **22** and supremum **24** K units. Replaying the full partial order puts each sample in its one permitted gap. On a compatible event order the distinct gaps can be filled independently, so either continuous endpoint can be approached without any equality of travel times. Both Level 202 collar widths give the same brackets. [Existing paid records](../../return_pilot/meter.json.gz) · [Independent reader](read.py)

| Preparation | O credits between its two samples, vacant / occupied | Additional Y→O tickets, vacant / occupied |
|---|---:|---|
| Ring, mark 22 answered | 28 / 27 | 23→36 and 57→96 / 58→103 |
| Ring, mark 22 withdrawn | 27 / 26 | 23→36 / none |
| Bypass, mark 22 answered | 28 / 28 | 24→37 and 59→100 / 23→39 and 58→102 |
| Bypass, mark 22 withdrawn | 27 / 27 | 24→37 / 23→39 |

Each arrow in the table gives Y's issue-page number and O's matching receipt-page number. Between the two samples O always records 26 K payments. The science signal adds a Y payment when it lands at O. Answering the later calibration pilot adds one more. These tickets account for the entire difference between the clocks on this exposure. For example, in the answered ring the measured mean is 23/28 K prefix ticks per O credit on the vacant preparation and 23/27 on the occupied preparation. This is an exchange between named observers whose clocks respond to their registered traffic. Recovering a gravitational time-dilation factor would need a source-sensitive rate that survives the traffic controls.

Run `python3 -IBS read.py` to verify every bracket and listed ticket on both widths.
