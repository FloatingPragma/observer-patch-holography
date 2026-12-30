# Two paid replies can amplify the signed reading at N · OW-09

After the 1940 flight lands at N (32676893), H (32676868) pays two different observers on the same purchased job. **If calibrated electrical readings on those two tickets add to $s$, and two source standards have opposite electrical readings, the response at N is $s/8$.** The receipts establish which tickets to measure and the factor of eight for an additive instrument. Their electrical readings remain open. [Work purchase and primary books](README.md) · [Exact reader](paired_outlets.py)

### What the two observers saw (2a, 2b)

On the first funded stage after capture, N pays H and H pays U (32674307). On the restoration stage H pays V (32676871). U also hears 32674328 during restoration. Its own book distinguishes that payment from the one made by H. The two payees agree which H ticket each received, without synchronizing their clocks. This occurs for both optical circulations and the short source substitute on both physical collars. A direct deposit buys the same job. With N initially vacant or the source off, one additional grant buys exactly these replies. Counting both of H’s payments therefore gives two even in a funded blank. [Actual purchases and controls](books.json.gz)

### What the calibration establishes

Let $q_i$ be the response per grant at source $i$ on the restored eight-worker instrument, and $g_j$ the signed gain of one exterior receipt at $j$. Even if all nine outlet gains differ, the 822-grant comparison for each source gives

$$
3q_N=q_D+q_Z+q_H,\qquad 3q_H=q_N+g_U+g_V .
$$

H pays N, U and V once each per full turn. D, Z and H are the three neighbours of N. The reader checks both equalities separately on every exterior payee's counts in all three preparations. Eliminating H gives **$8q_N=g_U+g_V+3(q_D+q_Z)$**. Only the cancelling reference $q_D+q_Z=0$ is needed to turn the two-ticket sum into eight times the N reading. To use the identity electrically, the same additive coupling must act on the source standards and the individually identified receipts, with a common gain for a receipt at each outlet across the two experiments. [Bilateral calibration books](../../../../photon/charged_target/converted_pair/opened_x.json.gz)

If the two-ticket sum is measured as $s$ with absolute error at most $\epsilon$, and $|q_D+q_Z|\leq\delta$ independently, then $|q_N|\leq (|s|+\epsilon+3\delta)/8$. If the electric meter also lifts the observed residue $q_N\equiv0\pmod 3$ in these units, **$|s|+\epsilon+3\delta<24$ forces $q_N=0$**. Without the residue premise the same measurement gives the continuous bound. With exact reference cancellation it would suffice to certify that both single-ticket gain magnitudes are strictly below 12.

The last cutoff is sharp. Increase the gains at U and V by 12 each, decrease those at 32674317 and 32676891 by three each, and increase the one at 32676979 by three. Alternatively reverse all five changes. Either choice preserves the six source standards and every nominal worker and outlet coefficient modulo three. H’s two gains then both equal +12 or both equal −12. Every other outlet has smaller magnitude. N reads +3 or −3, while X stays at −3. The nominal meter gives zero on both H tickets and at N. All three fit the same ordinary work bills, including the one-grant catch saving. Distinguishing these assignments would settle a charge premise on this flight. The identity and lightness of a decay daughter require separate measurements.

Run `python3 -IBS paired_outlets.py` here to check both dated tickets, the 24 restored source batches and the endpoint calibrations.
