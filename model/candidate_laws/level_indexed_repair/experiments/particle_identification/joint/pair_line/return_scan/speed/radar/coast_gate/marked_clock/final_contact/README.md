# One W tick encloses the final detector response

**W dates the last science intake at S strictly after its own tick 12 and before its own tick 13.** Tick 13 is the very payment that first carries the final payer's mark back to W. This bounds the time from S receiving the science to W registering it, including any waiting at S and the final transfer. If distinct local entries can share a physical date, the same bounds hold inclusively. No uniform period or clock at S is needed to locate either endpoint. [Marked clock and coast](../README.md) · [Plan](PLAN.md) · [Signed books](books.json.gz)

P (32676864) is the final payer into S (32670721) on both nine-contact coasts. Give P its own distinguishable mark after the optical capture, alongside the existing J and X source marks. W (32670726) buys one extra ordinary issue from its next door after receiving tick 12. That payment reaches S and is retired there. W and S retain their original inlet priorities. The two stations can match this sequence on both direct and X-returned shots:

1. W receives S tick 12, then issues the extra payment to S.
2. S receives that payment from W, then separately receives the marked science payment from P.
3. S issues its first ticket carrying P's bit to W; W records that same ticket as tick 13.

Consequently the response from **S's receipt of P's science payment** to W's dated detection takes at most the duration of W’s actual twelfth-to-thirteenth motor interval. The flight from V to S’s intake has its own bound. V launched between W ticks 8 and 9; S received from P between W ticks 12 and 13. A uniform W period places this portion between three and five periods.

**An early question reveals a false signal.** On the reflected shot W already carries the J and X bits from V’s earlier acknowledgement. When W sends its question after tick 11, S returns those two bits on tick 12 even though P has still to pay S. P’s independently applied bit first arrives on tick 13. A question after tick 13 follows the science intake. With V’s release withheld, P makes no payment to S and none of the fifteen ticks carries its bit. Removing the single question recovers all original physical contacts, in their original local order, for each corresponding preparation.

These observations bound the last detector latency on the enrolled instrument. They leave the eight preceding contact delays and the energy carried by the marked clock ticket open. Run `python3 -IBS read.py` for the bilateral order test and `python3 -IB acquire.py` to reacquire both senses on collars 8 and 9. [Reader](read.py) · [Acquisition](acquire.py)
