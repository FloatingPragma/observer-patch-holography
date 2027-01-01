# Does the return forecast outlive the original window?

**2a and 2b · Level-indexed repair v0.1.** Keep the [phase comparison](OFFSETS.md)
on mask 28, orientation one, decreasing priority. The extension through
B29 on the bounded Level 202 opening is exploratory. B learns U14 at
B17 and U26 at B29. Reserve the next two returns. No gap duration,
travel time or relative clock origin enters the forecast.

For n = 36 and 48 predict this sequence of matched payments. An arrow
leaves after the indicated credit, before the next one. Every label is a
credit on the named reader.

    U(n) → B(n+2) < B(n+3) → U(n+1) < U(n+2) → V(n+1)
         < V(n+2) → A(n+3) → Y(n+3) < Y(n+4) → Z(n+3) → B(n+5)

In the U–B registration predict that B first learns of U reaching n+2
at B(n+5), with the exact mark n+2. Test the payment sequence and the
reported mark separately. Check the prior U mark at B(n+4) equals n.
Shift the predicted return one credit earlier as a control. Check the
same predictions without adjustment on whole Level 5. Report failures,
including returns missing at settlement. Reverse the receiving priority
on the bounded opening as a further control on the direct B to U match.

Use the [same acquisition](../../circuit_run.py) and registrations A–B,
C–B and U–B on matched replicas, continuing to settlement in each case.
Check the two collars and scan orders on the bounded opening. Disclose
any dependence of the readings on the cut. The forecast uses recurrence
of the first two routes as a hypothesis. If a match holds, use order on
that route to bound the ratio of successive intervals at U, allowing
different waits and flights and using only local intervals at B.
