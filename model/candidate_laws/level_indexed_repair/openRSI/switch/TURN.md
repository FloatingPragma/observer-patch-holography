# One of 18’s credit intervals must outlast the next two

**2a and 2b · [Pair 21](RACE.md), original active arms.** On the
arm prepared at 33, compare three receipts of observer 18 on its
own clock. Write H for the proposed elapsed time from 103 to 104
and U for that from 104 to 106. The [three-echo conversion](RACE.md#what-three-matched-returns-cost-a-timing-model)
requires **H > U** on each of the three openings. The credit
increments are one and two. Consequently the converted average
credit rate must more than double. No choice of time unit or
unknown minimum flight time can rescue an affine reading here.

## A second measurement of the turnaround

Keep the hypotheses of the echo comparison. Each directed
contact has a fixed flight time of at least f > 0. Each ordered
turn has a fixed nonnegative wait. Use the same prices back to
the immediately preceding return at 7. This last extension is
a testable additional hypothesis. Denote preparations at 33
and 52 by A and B.

Let W be the 7 → 18 → 7 wait after 106 on B. Let P be the sum
of the two directed flight times between 7 and 18. Compare the
following [matched contacts](turn.py) on A.

* In the previous release from 7, ticket 53 to 18 reached 18 at
  103. The response, ticket 35, reached 7 at 140. This direct
  echo also takes P + W.
* After that return, 7 launched to 16 on 140 and received from
  16 on 141. Let L be this first echo duration. Ticket 54 to
  18 then arrived at 104. Thus H = W + P + L + G, where
  G includes all intervening time at 7 outside the echo,
  including the gap between releases. Only G ≥ 0 is needed.
* Ticket 54 began 7's second echo, completed by ticket 36 from
  18 at 7's credit 142. It takes P + U + V, where V is the wait
  after 106 at 18 on A, from 35 back out to 7. Matching this
  echo to B's direct echo gives U + V = W.

The first echo on B has 80 flights. If the first echoes also
match, L ≥ 80 f. Hence

    U ≤ W ≤ H − 82 f,
    H − U = P + L + G + V ≥ 82 f.

On A there are 74 flights within U, including the reversal at
18 from 9 to 9 with its wait of at least 6 f when the two echoes
at 9 match. Hence U ≥ 80 f and H ≥ 162 f. The sign H > U needs
only the second echo match and the transfer of the earlier
turnaround. In particular it does not depend on a prior
calibration of 9.

Normalize U to one. An independent upper bound H ≤ 1 then
rejects the conversion. For a proposed affine dating in units
of one credit with independent errors of at most e at the three
receipts, H − U equals twice the middle date less the two outer
dates, hence is at most −1 + 4e. Even e = 1/4 fails.
If the previous wait and the two echo matches at 7 have
absolute discrepancies at most d, a and b respectively,
the bound on H − U becomes 82 f − d − a − b.

## A separate check using only 9's clock

In the reference of pair 18, 9 received from 2 at 70, sent
ticket 24 to 18 and heard back from 18 at 71. Compare B at
76 and 77, with the same peers and ticket 26. Extend the
same prices back to this earlier comparison. The starting
wait at 9 cancels. The earlier route contains the turn
33 → 52 → 33 and has 76 flights on the first two openings,
70 on the third.

By the first echo match at 7, that turn costs the entire
surplus of B's first route over A's. The surplus contains
all eight flights and all seven internal turns of 9's later
echo, with 66 other flights left over. The replay checks
multiplicities before cancellation. Consequently the earlier
one-credit interval at 9 exceeds the later one by at least
**142 f or 136 f** respectively. Equal durations for just these
two locally similar intervals already fail. This test uses
neither the second echo match nor a timing assumption at 18.

## What can still fit?

Set each flight to one and the three reversal waits to 74, 6
and 80 as in [the first witness](RACE.md). Then U is 80 and H
is 162 + G. Both lower differences at 9 are attained on their
respective openings. Adding k ≥ 0 to the waits 7 → 18 → 35 and
7 → 18 → 7 preserves all three echo matches. Both H and U gain k.
With the other gaps fixed the ratio H/U approaches one from
above. No larger uniform ratio follows from these hypotheses.

The timing differences are predictions of a conversion.
The journals establish the contacts and credit counts. They
leave unequal credit durations, changing prices and unequal
echo durations available. No optical length, gravitational
strength or absolute clock rate is inferred.

Run `python3 -IBS turn.py` beside [race.py](race.py).
The replay reads the original signed journals and the last
five releases before the cut. It checks the two differences
as identities in flight and turn prices on all three openings.
