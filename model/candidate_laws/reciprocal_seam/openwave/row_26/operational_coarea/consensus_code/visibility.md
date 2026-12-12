# When does observer 59 learn that 58 was vacant?

On the [marked aperture](README.md), close 59–58 and compare two preparations of 58 with the same electric charge, first vacant and then carrying an upper weak single. Keep 56 vacant. The first four catalogues received by 59 agree in every entry. **At version five, 59 reads 0 in one case and 1 in the other.** The suppliers carry the two readings along 58 → 76 → 79 → 77 → 57 → 59. On the transferred aperture at 22, the corresponding path is 23 → 20 → 8 → 11 → 9 → 22.

[Receipt, messages and controls](visibility.json) · [Observer replay](visibility.py) · [Independent checks](visibility_test.py)

## What the detector can see

Use the same three orders about 59 and the order 9, 23, 28 about 22. Write X for the center and Y, B, C for its three ordered peers. Y starts vacant. Retain trials in which the first enrolled central service makes a strict birth. The mask K is the index of the missing peer, starting at zero. When Y is missing, the herald forces B's original vacancy. In the other two masks, B undergoes only quiet services. The journal records the original load.

The [engine](../../../../engine.py) uses the two endpoints' first enrolled sharp readings. On prepared copies give X the first ballot and its peers the next three in order. Hold all surrounding enrollments fixed. Use the native charged repair columns for the paired readings. Every peripheral stock is a single, including the compensating colours. The two weak exits of a birth give the same load records. The [primary implementation](../../../../coupled/coupled_run.cpp) can store operands even for an abstention. The replay overwrites all such operands and checks that the official journal inputs remain identical. A separate test alters an enrolled reading at just one end and the engine rejects it.

The replay groups copies with identical enrollment and measured home loads. For 420 accepted openings this gives 84 journal runs across the four panels. Run the [literal versioned repair](../../../../experiments/causal_order/versioned_repair.py) under opposite dispatch orders and compare the center's incoming messages against the compiled journal. Both dispatches agree. Trace the actual supplier and its preceding version on each delivery back to the home reading. Prices below use only the receiver's retained messages and specified additional detector records. Versions count X's own renewals. These trials use the released Level 1 and 2 wirings and prepared openings. They are distinct from the archived preparations.

## Sharp information prices

Let $x=P(K=0\mid\text{accepted})$, $p=1/15$ and $r=P(B=0)$ before the herald. Write $D(u\Vert v)$ for Bernoulli relative entropy in nats. With the same stock prior in each mask, $x=r/(2+r)$. Let $M=D(x\Vert p)$.

* Retaining only K costs $M$. Each of the other two masks has conditional probability $(1-x)/2$.
* Versions one through four also tell X the spare neighbour's original load. In mask 2 this exposes B's vacancy bit. In mask 1 B is still absent from the catalogue. The chain rule therefore gives a minimum $M+(1-x)D(r\Vert1/7)/2$.
* At version five X has both loads. The probability of B's vacancy on accepted trials is $3x$. Its bit alone costs $D(3x\Vert1/5)=M+(1-x)D(r\Vert1/7)$. This is also the sharp minimum on the complete [105-word record](../../../experiments/enclosing_survey/PRICES.md).

All three minima are attained together. Vary B's vacancy probability, keep its six other letters equiprobable and C independent uniform. No unobserved distinction within either vacancy class then changes the likelihood ratio. The same bound holds for correlated stock priors because the two masks that always fire admit every input pair. Changing C's distribution conditional on B at the same vacancy odds makes the later prices strictly larger in the test.

Let V denote squared response divided by the mean square of the observed likelihood derivative at the ordinary reference. To leading order a price d gives $|x-p|=\sqrt{2Vd}$ on a specified nonzero direction. The calibrated stock direction uses the [two charge-preserving ticket changes](stock_transfer.py). Its last column below uses the finite **add** bank rather than a derivative.

| Records retained with K | Distinct messages | V for vacancy only | V for calibrated tickets | Add bank, nats |
| --- | ---: | ---: | ---: | ---: |
| No other reading | 3 | 14/225 | 14/225 | 0.002760 |
| Catalogue through version 1 or 4 | 9 | 56/2025 | 351232/51622425 | 0.029627 |
| Catalogue through version 5 or seal | 21 | 4/225 | 2809856/747703125 | 0.053376 |
| Both external charge reports alone | 21 | 16/525 | 14/225 | 0.002760 |
| Version 5 and both charge reports | 55 | 4/225 | 1404928/724967325 | 0.102902 |
| Both full external stock reports | 105 | 4/225 | 1404928/724967325 | 0.102902 |

The additional charge and colour reports use the sharp exchange detector on matched copies. A colour single and an upper weak single have identical load journals but different charge reports. Two colour singles with different labels require the colour detector. The three colours retain equal relative weights in these trials. Consequently the 55 messages combining load and charge already reveal the full price, even though colour remains ambiguous.

This establishes what the named observers can distinguish. It does not select which of their records carries a horizon entropy budget, whether every attempted preparation must be charged, or how a probability bias is produced.

## Replay

Run from the research root with the sibling Collider and Node. The optional `--archive` argument names the mounted observations directory. The receipt records both release manifest digests. Give the test file explicitly.

~~~sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_26.operational_coarea.consensus_code
python -B -m "$pkg.visibility"
python -B -m pytest -p no:cacheprovider -W error -q model/candidate_laws/reciprocal_seam/openwave/row_26/operational_coarea/consensus_code/visibility_test.py
~~~
