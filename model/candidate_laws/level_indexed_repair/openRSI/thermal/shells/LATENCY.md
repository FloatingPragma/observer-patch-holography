# How steady can the same relay route be?

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** On the proposed square-root clocks, one of two exposures must have a longest relay delay **over 104.82 times** its shortest. Even restricting the comparison to 16 transmissions with matching local entries forces a factor **over 10.11**. An equal-rate comparison allows one constant delay. These are conditional predictions for durations. The books establish the route and order.

## Which messages?

Use command 0 and the first joint exposure with $X=312$ or $728$ at 3 and the rest of 1,040 at 10. Compare like intake priorities. This retrospective check uses the [registered marks and signed books](fronts.json.gz). The [common payment past](../PAST_93.md) reaches receipt 93 at both ends. The donors' funding records differ.

For $i=1,4,7,\ldots,91$, start at **receipt** $40[i]$. The next entry dispatches its mark. Follow the first issue onward at each relay, matching each payment to its receipt by directed ordinal.

$$
40\to23\to10\to3\to8\to19.
$$

The mark first reaches 19 at $19[i+1]$. Following the reverse route from there, 40 first learns that receipt at $40[i+2]$ or $40[i+3]$, alternating between the two. **Each arrival at 19 precedes the next start at 40.** This order holds even when the return lands exactly at the next start. It uses actual information transfers. No ticket identity or optical path is assumed.

For $i=1,7,13,\ldots,91$ the local entries from receipt through onward issue repeat byte for byte at each sending station, separately on each leg. Under reversed priority all 31 outward segments match this way. The intervening waits may differ.

**What if the handler knows every payer?** On the 16 outward paths the full groups of incoming payments at 40, 23, 10, 3 and 8 are respectively (23), (10, 40), (3, 23), (8, 10) and (3) at ordinary priority. Reverse each pair at reversed priority. Each group is a maximal run of receipts. The next visit after any nonempty intake must issue at least once before another intake. The relay's onward issue is in the next run of issues. The other 15 paths add payer 21 at 8. Even at reversed priority, where the entries starting at the matched receipt agree, the full groups at 8 differ.

Consequently a model pricing each directed flight and all handling by the incoming sender, ordered payer group and outgoing door gives the same total on those 16 paths within one stationary exposure. This assumes that these prices include the time to register the final receipt at 19. Different balances, earlier histories and extra waits can depart from this prediction. A signal's arrival before registration is a different measurement.

## A test on two local clocks

Use $-$ for 312 and $+$ for 728. Assume each observer assigns identical elapsed readings to the matched prefixes across exposures. During each exposure let $R_\pm$ convert a duration at 40 to the corresponding stationary duration at 19. Allow arbitrary clock origins and station gains. The [square-root hypothesis](FRONTS.md#which-clocks-fail) gives $q=R_+/R_-=15/11$. The argument works for any measured $q>1$.

Number the chosen transmissions from 0 to $N$. Let $A_j,B_j$ be consecutive start and arrival gaps at 40 and 19. Write $d_j^\pm>0$ for the duration from the starting receipt to arrival in 19's units in each comparison. This includes the wait to dispatch and all outward handling. The return only establishes order. Hence

$$
d_{j+1}^\pm-d_j^\pm=B_j-R_\pm A_j,\qquad d_{j+1}^\pm<B_j .
$$

Even two transmissions with a repeatable delay within each exposure would force $R_+=R_-$. To bound the required variation, let $m_\pm$ be the two minimum delays, $C$ the larger of the two maximum-to-minimum ratios and $D_j=q d_j^- - d_j^+$. Then $D_{j+1}-D_j=(q-1)B_j$. Bounding $B_j$ in turn by each next delay gives

$$
D_{j+1}-q m_->(D_j-q m_-)/q,\qquad
D_{j+1}+m_+>q(D_j+m_+).
$$

Apply the first inequality for $r$ gaps and the second for the remaining $p=N-r$. Using $D_0-q m_-\ge-C m_+$ and $D_N+m_+\le q C m_-$ gives

$$
 C(q^{1-p}m_-+q^{-r}m_+)>q m_-+m_+ .
$$

* For 31 transmissions take $(r,p)=(15,15)$. This gives $C>q^{15}>104.82$.
* For the 16 with matching entries add the inequalities for $(7,8)$ and $(8,7)$. This gives $C>2q^8/(q+1)>10.11$.

**Sharpness for the 31 successive launches and arrivals alone.** Normalize $R_-=1$. For $s>q$ set $d_j^- = s^{\max(0,j-15)}$ and $d_j^+=q s^{\max(0,15-j)}$. Put $B_j=(D_{j+1}-D_j)/(q-1)$ and $A_j=B_j-d_{j+1}^-+d_j^-$. For the first 15 gaps $B_j/d_{j+1}^+=(s-1)/(q-1)>1$, and for the last 15 gaps $B_j/d_{j+1}^-=q(s-1)/(s(q-1))>1$. Both next delays are below each B, so A is positive and both returns have positive time before the next launch. The two clock origins can be chosen separately in each comparison to realize the first delays. The maximum spread tends to $q^{15}$. Extra information on intermediate contacts could strengthen this result.

**Control.** Date each receipt by its index plus its latest opposite mark measured from the opening cut and floored at zero. Move the first receipt of 40 from 1 to 0. This equal-rate assignment respects the entire measured endpoint order and gives all 31 delays exactly three. Other events can be inserted in order between those dates.

The bounds concern the complete outward intervals. They also apply starting at the actual issues if the matched **issue** gaps repeat across exposures. Constant travel times for individual payments alone leave arbitrary local waits. Deciding between the clock interpretations needs an independent duration or a bound on that handling. Run `python3 -IBS latency.py` here for the [replay](latency.py).
