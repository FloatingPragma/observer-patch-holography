# Two receivers test the polarity of static work [OW-20]

**2a, 2b · A grounded scalar Coulomb potential has a sign prediction before anyone measures a distance.** Suppose the potential read by home $j$ from a source at $i$ is proportional to $q_i q_j$ times a strictly positive function of their separation. Switching sources can then reverse the signs at two receivers together, or preserve both. On the ordinary whole Level 0 opening, switching the source from home 1 to 10 reverses the signed work at receiver 6 and preserves its sign at receiver 3.

| Source home | Signed at 3 | Signed at 6 | Unsigned at 3 | Unsigned at 6 |
|---|---:|---:|---:|---:|
| 1 | −1,480 | −1,480 | 5,076 | 5,076 |
| 10 | −1,470 | +420 | 4,320 | 3,456 |

**The reading.** Placement 1, seed 5007, has 19 working homes and collector home 19. Each of the 38 source registers received 6,480 grants on its own copy of the settled bank. Each receiver dated its outgoing payments in its own book. Every batch cleared with all working holdings and ready doors restored. Group each receiver's payments into complete three-door turns. At receiver home $j$, subtract the number of turns in the odd lane from those in the even lane to obtain the signed reading $M_{ij}$ for an even-lane source. Add them to obtain $U_{ij}$. The odd-lane source at the same home exchanges the two receiver counts exactly. Thus half the difference between the two source polarities recovers $M$ even with a fixed receiver offset per admitted grant. The comparisons were selected retrospectively from the existing 7,102,080-payment archive. [Native receipts](../receipts.json.gz) · [Independent reader](read.py)

**What reciprocity establishes.** Both measured matrices are symmetric and have rank 19. On the paid working-home adjacency $A$, the reader checks $(3I+A)M=6480I$ and $(3I-A)U=6480I$ in integers. One turn sends one payment across each incident working contact into the opposite lane. Subtracting the lane balances gives the first identity, adding them gives the second. Reciprocity holds for both readings. The unsigned reading is positive at every pair.

**The sign test.** The four signed entries in the table have negative product. A separate fixed gain or polarity for each source and receiver preserves that product's sign, since each factor occurs twice. A Coulomb pair sign with a positive distance factor requires positive product. Errors smaller than 420 signed turns per entry preserve this test. Across triples of distinct homes there are 616 positive and 353 negative triangle products, whereas a single reciprocal charge assignment requires one triangle sign throughout. Even the *magnitudes* distinguish the two readings. Taking $|M|/U$ at the four entries, the product along the table's diagonal divided by the product along its other diagonal is **5/14**. Independent endpoint gains applied to a common kernel give one.

**Which zero is calibrated?** An additive reference per receiver for a given ordinary grant dose cancels under lane reversal. A reference that itself reverses with the source can survive this subtraction. In measured turn units adding 1,531 to every off-diagonal signed entry makes all entries positive and retains reciprocity. The raw sign test therefore requires either the measured grounded zero or an independently justified electric reference.

## A comparison that allows a different zero for every source

Can a single positive propagation kernel explain both series after recalibrating the two ends? Let $M_{ij}=b_i+s_i t_j f(U_{ij})$, with an arbitrary reference $b_i$ per source in common turn units, arbitrary signed source and receiver gains, and a positive monotone $f$. The assumed monotonicity means that the unsigned reading independently ranks the same propagation factor.

At source 0, receivers 3, 4 and 8 each read $(U,M)=(4320,400)$. Receiver 2 reads $M=-1480$, so the source gain is nonzero. The three tied receivers must have equal gains. At source 1, these same receivers give

| Receiver home | 3 | 4 | 8 |
|---|---:|---:|---:|
| Unsigned | 5,076 | 4,212 | 3,672 |
| Signed | −1,480 | +410 | −130 |

As the unsigned readings decrease, the signed readings rise and fall. Subtracting any source-1 reference preserves this reversal of order. It defeats the common monotone kernel even with a separate zero per source. This comparison does not grant an independently tunable response to each source–receiver pair.

**Implication for OW-20.** The grounded odd-lane count fails as a direct static electric potential, and ordinary unsigned propagation fails as its common range calibration on these preparations. A physical electric probe could measure a different work difference, and a finite boundary or a directional force could give different signs. A test of the actual Coulomb limit still needs the work on independently identified charges at independently calibrated separations. Receivers 3 and 6 give a concrete choice of contacts on which to compare such an instrument. Run `python3 -IBS read.py` here to repeat the comparison from the archived books.
