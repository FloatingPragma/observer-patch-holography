# Can two low deposits do more work than one high deposit?

**Observer 33360908 can pay a fixed neighbour after receiving the two low deposits together. Either high deposit alone leaves it one grant short.** The task is always its first payment through door 0 to 32674323, which confirms receipt. The two low deposits came from different catchers. Each reaches the meter through the same final contact as one of the highs. The measurement uses no flight-time or energy unit. [Two original emissions and catcher prices](../README.md) · [Bilateral task records](books.json.gz)

### What the observers did

Use the original A and B emitters, six-resident ring and four initially vacant catchers. Add occupied guides downstream of the catchers. Their starting doors preserve the original eighteen local price settings and send the first query payments to the common meter. On each complete AB or BA programme the science tickets, cut by cut, reproduce the earlier archive. After those releases, each of the four catchers gets exactly one query grant. On separate copies, permit payments along one high path or both low paths. Hold the meter until the route permissions finish, then ask it to pay its neighbour, supplying one grant after each refusal. Reversing the order of the two low queries gives the same price.

To compare the releases with **identical query permissions**, prepare fresh catchers on two additional banks. For A, use the initial ring doors. For B, use the doors reached after A issued twice and ring station 33363969 issued once. The resulting individual science words reproduce the first and second stages of AB respectively. The latter preparation supplies the advanced doors and fresh catchers. On each bank open paths 1, 4 and 2 in the same order, or paths 1, 4 and 3. Each such programme queries both low catchers and exactly one high catcher. Only paths receiving a science deposit can make the first payment. All four query grants stay fixed, including at the unselected catcher. Resident guides and permission to service them are part of the instrument.

| Preparation with either fixed set of permissions | Receipts at 33360908 before its task | Extra grants needed at 33360908 |
| --- | ---: | ---: |
| Source off, either ring opening | 0 | 2 |
| A, with the selected high deposit | 1 | 1 |
| B, with both low deposits | 2 | 0 |

The two input payers at the meter are 33360911 and 32674323. A high or low on the first side shares the last three contacts, and a high or low on the second shares the last two. Source-off, isolated, paired, reversed-query and deposited-unit controls reproduce on two physical Level 202 collars and both receiving priorities. The independent reader checks every permitted payment or refusal. [Native acquisition](acquire.py) · [Independent reader](read.py)

### What this can say about the mass spectrum

Let $H$ and $L$ be the proposed translational stopping energies of the two classes. For the four measured pairings, isolated two-body recoil against the same reference gives $(m_{\rm high}-m_{\rm middle})/(m_{\rm middle}-m_{\rm low})=H/L$. The terrestrial charged leptons would therefore require $H/L$ near **15.895**. These are gaps between rest masses. [Recoil derivation and terrestrial inputs](../SPEED.md)

Suppose each path transmits an additive contribution $g_i E$ from input energy $E$ to a common detector, with positive, stable gains and the same background. The threshold can be nonlinear as a function of the total, provided a larger input cannot undo a payment. Highs use paths 2 and 3. The measured failure of each high and success of the two lows require
$$
\max(g_2,g_3) H < (g_1+g_4)L.
$$
If transmission depends only on the final input slot, $g_1=g_2$ and $g_4=g_3$, so **$H/L<2$** even with different gains for the two slots.

**Four independent path gains.** Give a single native standard grant to catcher 1 alone, catcher 4 alone, or each of catchers 2 and 3. In every case query all four paths with the same grants and permissions. Each low-path standard alone leaves the meter one grant short. The two high-path standards together pay. If these standard deposits supply the same positive physical energy $Q$ at their respective extraction inputs and the gains apply to science and standards, then $g_1 Q$ and $g_4 Q$ are each below $(g_2+g_3)Q$. Consequently
$$
\frac HL < \frac{g_1+g_4}{\max(g_2,g_3)} < 4 .
$$
The bound is sharp for these threshold readings. In units with $Q=1$, take a threshold $1+\epsilon$, both low-path gains 1, both high-path gains $(1+\epsilon)/2$, $H=2/(1+\epsilon)$ and $L=(1+\epsilon)/2$, with $0<\epsilon<1/3$. For standards and for science, the blank needs two unit top-ups, every singleton needs one, and every tested pair pays unaided. The ratio tends to four as $\epsilon$ decreases to zero.

Thus a common monotone threshold and even four different fixed gains cannot reconcile the measurements with the terrestrial hierarchy **on this calibration**. The native controls measure a grant's ability to fund a payment. Establishing equal incident energy for the standard grants and the same energy response for a moving product requires an independent physical calibration. Work drawn from the occupied guides, energy left at capture, and a response dependent on the type of incident excitation could change the comparison. A [late intervention on B's companion](../late_reference/README.md) separately tests the momentum-balanced pairing itself.

Run `python3 -IBS read.py` for the archived comparison and `python3 -IB acquire.py` in the simulator environment for the native replay.

[Testing the same pooling paths on the complete Level 1 sphere](LEVELS.md) separates the shared initial prices from a later difference in which observer can pay.
