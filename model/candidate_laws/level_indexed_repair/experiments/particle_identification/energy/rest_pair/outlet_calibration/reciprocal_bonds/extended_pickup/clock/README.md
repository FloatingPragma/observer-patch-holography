# Can the two buyers power and date each other’s returns?

**N and K closed 73 round trips with the work they collected from one 5,421-grant discharge.** Starting at K and withholding one of its own 147 receipts reduced the count to 72. Starting at N retained 73. A single original B capture powered one complete exchange when two prior paid sales had aimed K’s door at N. Removing the captured grant or preparing a blank gave zero. These results match the [plan published before the new trials](https://github.com/FloatingPragma/observer-patch-holography/commit/bd53653f4f44f368437332e73a4b4f7a44f010f9).

N (32674335) and K (32674328) are adjacent observers in the [weighed-source pickup](../README.md). N recorded 2,584 and K 147 actual receipts in the restored large run. Only the receiver on duty could spend. B and the other recipients stayed closed to further service. Next-door surveys on spare copies established that N’s first issue goes to K and K’s third issue goes to N. We parked the four N and two K receipts from the earlier warm-up before starting. Each subsequent payment to the other buyer hands it the turn. All further work is paid out of collected and exchanged grants. There is no fresh clock funding during a trial.

| Source and start | N’s local clock | K’s local clock | Completed returns |
| --- | --- | --- | ---: |
| Batch, N starts | First issue to K 2,589; first reply 2,590 | Receives at 150; replies at 153 | 73 |
| Batch, K starts | Receives at 2,589; replies at 2,590 | First issue to N 152; first reply 153 | 73 |
| Withhold one K grant, N starts | 73rd issue to K 2,877; 73rd reply 2,878 | Receives at 438; replies at 441 | 73 |
| Withhold one K grant, K starts | Last receipt from K 2,871; replies at 2,874 | Last issue to N 436; last reply 437 | 72 |
| Original single, N starts | Issues at 2 | Receives at 1; pays another neighbour before exhausting its fuel | 0 |
| Same single, K aimed at N | Issues at 2; receives K’s reply at 3 | Receives at 3; replies at 4 | 1 |

The numbers are entry ordinals in each observer’s own signed book. In the N-first batch N also issues a 74th call. K records it but cannot buy a reply. The held single gives N one work receipt and K none. The optional two-grant setup buys exactly two K issues to its other neighbours. Both deliveries are parked and the participants retain no setup fuel. The first real work receipt can now make a round trip. Direct local replacement of the capture gives the same comparison. No timing run restarts the original B source.

## A conversion from work to returns

Let the starting buyer have n spendable grants and the other have m. Measure the first costs a and b from their paid doors, counting all issues through the first one to their peer. Each cost ranges from one to three. Each later peer payment requires three issues because the door has completed a turn. The starter receives one grant back per completed round. The other buyer receives its first grant before it must issue a reply.

At least k rounds, for k ≥ 1, can be paid when both n ≥ a + 2(k − 1) and m ≥ b − 1 + 2(k − 1). The first exchange accounts for the a and b − 1 thresholds. Each additional exchange spends three from each clock and delivers one back to each, adding two to both thresholds. The resulting exact return count is max(0, 1 + floor(min(n − a, m + 1 − b)/2)). The [cold reader](read.py) checks this formula against the directly counted responses on all fourteen protocols in each of the eight original source panels.

This is a relative, work-funded clock on a specified adjacent exchange. The entries establish order, causal return and how much measured fuel buys each return. The source is disconnected during timing, so this measurement supplies neither a duration for the original discharge nor a conversion to proper time. Returns do not establish relative lengths or gravitational slowing.

Run `python3 -IBS read.py` here to recover each mark from receiver records, pair the signed operations, and check the withholding controls. Run `python3 -IB acquire.py` to regenerate the sources and all 112 native timing trials at both widths, priorities and service orders. The [clock archive](books.json.gz) has SHA-256 `ad943a908b93b08ba91cb5799d9ff250b131b145496170a8a49e81fad29f5001`.

[Replay the three controls in the Collider](https://ldc.floatingpragma.ai/?view=openwave&experiment=earned-work-return-clocks).

When [every home resumed ordinary repair](free_return/README.md), the aligned single still powered the first return. Seven free transfers brought the patch to rest. The matched blank and a withheld single produced no transfers.
