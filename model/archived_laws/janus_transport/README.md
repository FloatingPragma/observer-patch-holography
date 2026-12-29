# Janus Transport

**Archived on 29 December 2026.** [Level-indexed repair](../../candidate_laws/level_indexed_repair/README.md) is the OPH reference repair law. The results below belong to this experiment on Janus and its stored spheres. See [the archive](../README.md#janus-and-its-experiments).

A home can store a second response behind a sharp answer. **Reversing three circuits changes its measured correlation from +0.853 to −0.612.** The same detector with fixed memory gives +0.013 in both directions. Each average uses 3,840 home histories including every negative decision. All ordinary comparison pages before the late probe agree between the two runs.

This is an experimental repair and memory rule. [Janus](../janus/README.md) is the reference candidate. The final law remains open. The result above belongs to the new rule alone.

[Plan](PLAN.md) · [Derivation](DERIVATION.md) · [Scorecard](SCORECARD.md) · [Exact calculation](certificate.json) · [Receipts](trial.json)

## 1 · What is protected?

In [Janus Retain](../janus_retain/LOOPS.md) a sequence can return a response on a rare branch. [Four-slot correction](../janus_retain/PROTECTION.md) would require a change to the individual updates. Here the home retains a separate set of six contrasts. Its ordinary reply changes their orientation and preserves their length. Every possible outcome admits a reversal on that response. The extra memory is a design choice.

The [law](law.py) uses the [Janus Balance](../janus_balance/README.md) pulse service and its delivery rule. An author writes its opening at its first local count. Before the next reply it receives the last reports of its three neighbours and forwards any new opening by origin. Induction gives exactly the successive contact shells. Each complete screen has equal last distances at all homes, 5 or 11 here. A least advanced unfinished home is always eligible. Each step uses only the earlier records and its own ticket. Counts, newly delivered origins and the final delivery are independent of eligible order. [Tests](test_transport.py) compare all three schedules and reject a damaged book.

For a signed input $p$ and a sharp request $q$, the home and its service peer record signs $x,y$ with product $w$. Either first sign together with decision $w$ has probability $(1+w\,p\cdot q)/4$. The new signed port is $e=wq$. The home turns its six contrasts by the shortest rotation from $p$ to $e$. It never uses an external time or a measured target phase. The [classification](DERIVATION.md) gives two minimal four-dimensional representations under explicit assumptions. They predict the same ordinary answers and differ on the late probe. The hypotheses include a complete second two-level response in each certainty sector and preservation on every certain input.

## 2a · Read the response on a withheld question

Start each author on a uniform port and ask for 0. Its first sign supplies the fair opening label. Register the signed reply at 0, using the half turn that flips both 0 and 1 if necessary. Write the additional response along registered 1 times the label. This preparation discloses the label in the opening. The experiment tests retention and the specified late detector. A reader with the full book can also calculate the answer probabilities classically.

Even authors ask along $0,1,7,0$. Odd authors reverse this path. Repeat the three edges three times on the larger screen. A negative decision changes the registration of future questions by a half turn in the edge plane. The [proof](DERIVATION.md#2b--all-decisions-can-be-used) shows that the registered response follows the same nominal rotation on every branch.

At local count 4 or 10, ask the **second response** at registered 7. The [late switch](../janus_retain/law.py) expresses a sharp question in the retained frame and returns the two signs through the same pulse service. It has a common public request flag. Its setting depends on the stored contrasts. The question and register are supplied apparatus. A service peer can score the result from the reported port and product. Every home completes coverage and the last delivery after this test.

Use two controls. First keep the response fixed in the opening frame and ask the same registered detector. Then keep both response and detector fixed in that opening frame. These choices separate a change of memory from a change of question. Reusing the preparations across arms makes the controls paired.

## 2b · Compare reports on the two screens

[The reader](trial.py) takes the opening of each author from home 0. It retrieves each later page at the service peer on the next delivery and checks it against the author. All 38,400 comparisons of opening and late reply matched their records. These are 12,800 author histories in each of three arms. The observable is the opening first sign times the late product. The common early digest covers the intervening ports and both signs in delivery order at the reader. A replay also checks every opening.

| Homes | Circuits | Memory and detector | Forward prediction | Forward mean | Reverse prediction | Reverse mean |
| ---: | ---: | --- | ---: | ---: | ---: | ---: |
| 20 | 1 | Turn and register | +0.8472 | +0.8602 | −0.0472 | −0.0555 |
| 20 | 1 | Fixed and register | +0.0400 | +0.0594 | +0.0211 | +0.0125 |
| 20 | 1 | Both fixed | +0.4472 | +0.4516 | +0.4472 | +0.4508 |
| 80 | 3 | Turn and register | +0.8472 | +0.8526 | −0.6000 | −0.6120 |
| 80 | 3 | Fixed and register | −0.0010 | +0.0130 | −0.0017 | +0.0130 |
| 80 | 3 | Both fixed | +0.4472 | +0.4557 | +0.4472 | +0.4771 |

Each mean uses 2,560 or 3,840 products. Assuming independent tickets at distinct authors and bookings, the simultaneous 95 percent Hoeffding half widths for the twelve means are $\sqrt{2\log(480)/n}$, or 0.0695 and 0.0568 rounded up. The requests and products here depend only on each author's own tickets. Shared deliveries never give additional samples. The union bound allows dependence across arms. Fixed seeds implement the independent ticket model by pseudorandom draws.

An additional check uses the strings with positive decisions throughout. The final setting then equals the opening registration of 7 in every arm. On the smaller screen the two signed totals are $830/974$ and $-70/994$ under transport, versus $426/974$ and $460/994$ in both controls. These are descriptive subsets outside the twelve planned means.

### Limits

The [native directions](DERIVATION.md#why-there-are-exactly-ten-returns) allow exactly ten return angles. The second response cannot resolve an arbitrary count and its cycle is driven by the requests. There is no independent elapsed time calibration. The orientations describe detector settings. They supply no measured spatial depth, particle motion, source response or mass. The calculation does not establish a coherent quantum memory in the hardware.

## Replay

Run from the OPH root with the model dependencies installed.

~~~sh
python -m model.candidate_laws.janus_transport.certificate
python -m model.candidate_laws.janus_transport.trial
python -m pytest -q model/archived_laws/janus_transport
~~~

[The survey](trial.json) gives the first seed, count, native atlas SHA-256 and SHA-256 over the sequence of binary book digests for each arm. The 256 and 96 consecutive bookings per arm start at 14250000 and 14252000. The order is the seed modulo three. Each direction lists pairs of sample count and signed sum by decision string, earliest bit first and negative coded as one. Empty bins remain explicit. [Independent replay](audit.py) reconstructs the registration by the oriented rings and the response by Rodrigues' formula. [Exact forecasts](certificate.json) use triples $[a,b,d]$ for $(a+b\sqrt5)/d$. The journal replays use the OPH implementation of the experimental rule. The Collider reference kernel runs Janus.
