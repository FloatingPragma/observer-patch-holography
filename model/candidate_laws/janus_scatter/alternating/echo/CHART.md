# Can two measurements recover the same chart?

**Janus Scatter · Echo control · 2a and 2b.** Yes, for the contacts. Matching messages gave 240 directed slot correspondences. Independently the response of the turns to occupied inputs gave the same three neighbours for each of 80 homes. On 256 withheld bookings, the two reconstructions together predicted every later contact label and every published turn from the first incoming triples. Binary cancellation prevents interpreting a missing response as absence of a connection. The final law remains open.

[Plan](CHART_PLAN.md) · [Inference](fit.py) · [Releases](chart.py) · [Counts and digests](chart.json) · [Tests](test_chart.py)

## 2a · What the readers use

All openings are ordinary draws. At each home the reader knows its local slot order, how to read an addressed word and how to distinguish an empty contact from one carrying either tag. It has the turn of a published word and the order in its own book. The two comparisons assume stable author identifiers and matched receipt indices across releases. The apparatus uses the wiring to extract the local slots. Neither fitting procedure receives the wiring. Both use records from the same releases, so agreement is a comparison of methods on common data.

On 256 smaller settlements, home 0 among 20 authors observed all 27 triples of empty, negative-tagged and positive-tagged inputs. Each gave a single outgoing triple. The detector stores this table without assuming a turn rule.

## 2b · Two ways to find neighbours

**Match words.** For each outgoing slot on 80 homes, keep the string of labels on the first new publication across 128 training releases. Compare it with the strings received on receipt 2. Every outgoing slot matched exactly one incoming slot. Reversing the correspondence twice returned the same slot.

**Measure response.** Supply the second reader with just two bits per author at each of entries 1 through 11. One bit $u$ reports whether an odd number of occupied inputs arrived. The other $v$ reports a negative turn. Use column vectors over the two-element field. Assume a common linear response ordered by the number of intervening publications,
$$
v_r=\sum_{d=0}^{r-1}G_d u_{r-d}.
$$
Each matrix has 6,400 initially free binary entries. The first inputs span all 80 coordinates. Solve for $G_0$ from the first publications, then subtract the known terms at each later entry. The remaining equation is $G_{r-1}u_1$ equal to the residual. Full rank fixes every column. Any inconsistent remaining row would fail the test.

The immediate response was the identity. At delay one, besides the home itself, three other homes responded. All three agreed with the word matches at every home. Every matrix was symmetric. Reciprocity, locations of nonzero entries and the number of contacts were withheld from the response solver.

## Withhold every later reading

Freeze the 27 entries, the 240 correspondences and the eleven matrices. On each new booking supply only the first incoming triples. Look up the outgoing triples, deliver them along the learned contacts and repeat. Predict the turns from the resulting input parities. The comparison uses no future inputs. The results count errors on receipts 2 through 12 and publications 1 through 11.

| Predictor | Wrong contact labels out of 675,840 | Wrong turns out of 225,280 |
| --- | ---: | ---: |
| Two frozen reconstructions | 0 | 0 |
| Swap destinations of outgoing slots 0 and 1 | 44,526 | 46,932 |
| Keep only immediate and one-step matrices | 0 | 91,947 |

The swap is a detector control. The second control leaves sign predictions unchanged because they have their own measured dictionary. These are counts of correlated reports. There are 256 independent test bookings under the ideal draw assumption. This analysis pools authors after settlement. It does not show that one inhabitant had the entire input vector before the predicted readings occurred.

## Why first response does not give a ruler

A matrix column predicts a change from one isolated input bit with the other inputs held fixed. The actual preparations use many moving inputs. The inferred column is a response coefficient, not a release with a source that vanishes after one entry. On 4,160 of 6,400 ordered pairs including self-pairs, the first nonzero coefficient arrived at the minimum number of chart links. On 240 it arrived one entry later. On 2,000 there was no coefficient at any measured delay.

Let $A$ be the adjacency matrix recovered from either method. The [local operation](README.md) gives the following independent check.
$$
G_0=I,\quad G_1=I+A,\quad G_{d+1}=(I+A)G_d+G_{d-1}.
$$
Every measured column agrees with this calculation. A shortest path of length $d$ contributes one to $G_d$ because only $A^d$ can reach that far. An even number of shortest paths cancels. Adding a local memory step can change later coefficients while leaving the first cancellation intact.

## A constraint on a wider family of repairs

[Exact counts](algebra.py) · [Independent shortest path check](test_chart.py)

Consider linear local updates on a fixed chart with the same coefficients at every home, treating all neighbours alike through their sum. Allow any fixed number of local memory components. An input acts at its own home, and the reader takes a common local linear output. The time sequence may change the common coefficients. Start the perturbation with no other changes. Every response block is a polynomial in $A$. At each step a local term preserves the polynomial form and the sum over neighbours multiplies it by $A$. Adding memory components or mixing them locally preserves the same form.

For homes $i,j$ take the greatest common divisor of the integer counts $(A^k)_{ij}$ for $k=0,\ldots,n-1$ on $n$ homes. The characteristic polynomial has integer coefficients and leading coefficient one. By Cayley–Hamilton the same divisor divides all higher counts. A zero entry of every power modulo $m$ therefore excludes a response there for the entire class over arithmetic modulo $m$. If the divisor is nonzero modulo $m$, at least one power is nonzero there. That permits a response without forcing it for every update.

| Homes | Divisor and number of ordered pairs | Invisible modulo two |
| ---: | --- | ---: |
| 20 | 1 on 320, 2 on 60, 6 on 20 | 80 |
| 80 | 1 on 4,400, 2 on 1,800, 4 on 180, 12 on 20 | 2,000 |

Thus all 2,000 missing coefficients on 80 homes stay zero for any number of steps in this mathematical class. The calculation does not extend an actual settlement. It also leaves joint nonlinear detectors, distinct contact directions and moving sources outside its exclusion.

For a scalar additive update the smallest modulus above one allowing a nonzero response somewhere in the sequence for **each** pair on both charts is five. Two, three and four all divide some entries of the divisor table. Five divides none. If response at the shortest possible delay is required, the smallest modulus is seven. The shortest path multiplicities on 80 homes are 1, 2, 3, 4, 5, 6, 10, 12, 32 and 36. On 20 homes they are 1, 2 and 6. Every smaller modulus divides at least one of these counts. Seven divides none. Repeated multiplication by $A$ suffices for the stated arithmetic possibility. These bounds neither select an OPH port nor show that a larger alphabet is necessary for directional or nonlinear repairs.

[Replay commands](README.md#replay). The response digest lists columns by increasing delay then home, each in ten little-endian bytes. The timing table uses $-1$ for an absent response. No proper time, distance or gravitational source is inferred from this timing.
