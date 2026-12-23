# Did the retained direction make the trip?

[Fold](../README.md) · [Plan](ECHO_PLAN.md) · [Service](echo.py) · [Records](echo.json) · [Independent check](test_echo.py)

**2a · Observer measurements.** At A, four signed reports distinguish sending the retained direction through B and C from leaving it at B and sending a spare. They do so on every matched Y experiment on both spheres. A change to X inside the loop removes the advantage on the travelling arm. This is a new apparatus using Fold's [serial comparison service](../relay.py). The final law remains open.

**2b · Shared events.** A, B and C are homes 2, 3 and 8, or 10, 13 and 33. Seams (6,0) and (6,3) meet at B. All homes receive each comparison. Matching the two arms by seed, every question and every delivered packet through the last handoff agree, including the number of failed returns. Only the terminal answer changes in the Y comparison. A single arm suffices for the reader. The pairing is a control on the implementation.

## A sign acquired during a loop

Start A at X. A handoff joins a fresh X at the destination to the incoming direction by ZZ, with answer $s$. Release the sender along its physical Y, with answer $h$. The receiver keeps the result. The two readings are fair conditional on all earlier ones. For an incoming $(x,y,z)$ the retained direction at the next owner is
$$
 (h y,-h s x,s z).
$$
For an X release it is $(hx,hsy,sz)$. Substitute the signed chart in the real combination rule. The fresh pole has zero Z component, and the sender's release is transverse. The [independent calculation](test_echo.py) asks the full two-tip table about both answers and the two surviving roles, including an oblique input.

The opening from A to B puts the retained direction at $-s_0h_0 Y$. B has a spare X. Send the retained direction or the spare from B to C and back. Keep sending the same returned tip. For signs $(s,h)$ outward and $(u,v)$ back, the Y component changes by the factor $-huv$. Continue while this is positive. End on the first negative factor. The programme tests only three signs delivered to B. Each completed loop has probability one half of ending the procedure, independently of the earlier loops. In the ideal experiment the probability of reaching 128 unsuccessful loops is $2^{-128}$. The replay treats that as a failure.

Consequently any number of unsuccessful loops leaves a travelling Y pole unchanged. The last loop reverses it. A parked pole stays unchanged throughout. Return the retained direction to A with Y release $h_f$ and read X there with result $r$. The product
$$s_0 h_0 h_f r$$
is positive for travel, negative for parking. It does not use a count or a sign from inside the loop.

With X releases inside the loop the factor becomes $shuv$. The earlier stopping test leaves an independent fair $s$ on the final loop. The outcome for travel is then fair. Changing the detector can change the realized signs and thus the number of loops, even at the same seed. An initial replay check incorrectly required the two different settings to stop together. The corrected comparison requires identical prefixes only within a setting.

## Delivered results

| Homes | First loop stops, Y | Longest Y sequence | Positive, travel Y | Positive, parked Y | Positive, travel X | Positive, parked X |
|---:|---:|---:|---:|---:|---:|---:|
| 20 | 262 | 11 | 512 | 0 | 246 | 0 |
| 80 | 265 | 8 | 512 | 0 | 240 | 0 |

All entries except lengths are out of 512. The four registered fair-rate checks lie within the simultaneous radius 0.081 rounded upward. Reversing service reproduced every delivery. Each row of the [record](echo.json) has two loop counts in Y and X order, then four decoded signs in table order and a multiplicity. For each booking hash the ordered binary SHA-256 digests of the four packed deliveries, then hash the booking digests in seed order. The [plan](ECHO_PLAN.md) gives the preparation and seeds.

The result excludes predicting this last sign from the common prefix alone across the two preparations. It does not establish an independent duration of flight. For instance, an alternative apparatus could leave the retained direction at B and reverse its transverse sign when the last loop ends. For this input the remainder of the record would agree exactly. Additional idle waits also change no question. The test identifies which of the two registered procedures ran, under the stated handoff law. It does not identify a particle.

~~~sh
python -m model.candidate_laws.fold.transfer.echo
python -m pytest -q model/candidate_laws/fold/transfer/test_echo.py
~~~
