# What comes back on the second tag?

**D can still hear the original source in the second echo, even though H's second match has lost it.** Five contrasts distinguish the initial correlation from an alteration of the first exchange. The sixth is a prediction. Every one of these trials has the same interval between the two arrivals. Both material and tags remain in the running exchange.

[Wait before replying](delayed_reply.md) · [Three-station control](tag_triangle.md) · [Calculated records](live_tags.json) · [Exact propagation](live_tags.py) · [Independent replay](test_live_tags.py) · [Lean inversion](LiveTags.lean) · [Source at the first visit](../row_26/action_flow.md) · [Two transmissions and entropy](../row_26/continuing_entropy.md)

## 2a · Two local histories

Use the [registered nine holders](../row_26/nine_markers.md), release `20261203-electric-seams-v1`, run `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. These are simulated follow-ups. Keep the [closed electric exterior](live_range.md) for equal-charge colours. Start just before DG. Use the [product lottery](../row_26/relay_entropy.md) on G and H with odd frequency p=1/6, 1/3 or 1/2. Other colours are independently uniform. Repeat DG, GH, GI with BC, CD with BF, then DE with AB. Count **each observer's continuing writes, including waits**. Alignment of the release marks, local instruments, control settings, ideal replacements between visits and sufficient histories are supplied.

| Who | Own events | Local marks |
|---|---|---|
| D 1549354381 | Send X₁ then X₂ | 0, 5 |
| H 1549354375 | Test the corresponding X and send a reply | 2, 7 |
| D | Test Y₁ then Y₂ | 11, 16 |

For each message independently agree on two random rays X and Y from the twelve three-colour basis rays. D privately chooses X or a uniform blank. H checks X. Only after a match can the reply bit select Y instead of a uniform blank. On a miss H always supplies a uniform colour. D checks Y even on a miss and replaces its colour by an independent blank after the first return. Keep every outcome. Use independent send and reply bits. Repeat the entire schedule, averaging over the other message. The source settings need never be announced to the receivers.

DG then GH is the first way D's input can matter at H. After H turns, its next GH is at 7 or 12. The first subsequent DG is at 11 or 16. Earlier interventions at other holders cannot carry the private reply bit. The positive contrasts below prove that information arrives on those first opportunities. These are differences of frequencies over repeated trials, without perfect single-shot discrimination.

* F is H's match difference between tag and blank.
* B is D's match difference between reply enabled and disabled on **send blanks**.
* C is that same reply difference on tag sends minus B. No conditioning on a successful forward answer enters the denominators.

| p | F₁ | F₂ | C₁ | C₂ |
|---|---:|---:|---:|---:|
| 1/6 | 1/8 | 1/6 | .01010132 | .01121304 |
| 1/3 | 1/6 | 1/6 | .01220703 | .01171875 |
| 1/2 | 5/24 | 1/6 | .01431274 | .01222446 |

**Where the memory lives.** Once the first settings and recorded answer are averaged, replacing H leaves a [DG odd frequency](../row_26/action_flow.md) of \(1/3+3(p-1/3)/4\) on the native release. H has no intervening contact before its next GH. Its fresh colour makes F₂ universal. The rest of the guide can still influence the return. Additionally replacing G at two destroys that memory and gives \(C_2=3/256\) for every p. The first forward reading stays intact. The first echo becomes \(C_1=F_1/12\). These are distinct controls on the signal path.

## A calibration that does not use the final return

Only on the **first DG**, allow a control replacing the native turn by a mixture of it and its conjugate, with mean sign λ. Native is +1, reversed is −1 and zero gives a fair classical swap lottery. Put \(d=p-1/3,\ u=d\lambda,\ z=d+2u\). Allow common positive gains f and g on the final reported contrasts at H and D, respectively. For example the observer can replace a fixed proportion of reported answers by independent blanks **after** making the decision to send. Source-dependent losses and failure of the decision itself are separate errors.

The exact calculation gives

    12 F₁ = f(2+3u)                         6 F₂ = f
    36864 B₁ = g(1024−93z)             589824 B₂ = g(16384+197z)
    147456 C₁ = g(2048−248λ+4932u−1023z)
    9437184 C₂ = g(110592+9545z).

Obtain \(f=6F_2,\ g=36(197B_1+1488B_2)/1685\). Then

\[
 z=\frac{589824(B_2-B_1)}{1685g},\quad u=\frac23(F_1/F_2-1),\quad
 d=z-2u,\quad \lambda=\frac{2048+4932u-1023z-147456C_1/g}{248}.
\]

Check \(u=d\lambda\), the allowed parameter ranges and the unused C₂. Even at p=1/3, the first joint echo distinguishes the sign controls while both forward matches and the second echo agree. A different independently measured quantity, the [three-colour product](../row_26/action_flow.md) at one, must equal \(-u/6\).

For absolute contrast errors ε and f,g≥1/2, the errors in f and g are bounded by 6ε and 36ε. Use \(|z|\le1/2,\ F_1/F_2\le5/4,\ |C_1/g|\le.020\) over the specified controls. For ε=10⁻⁵ the following bounds give errors below .015 on p and .084 on λ.

    e_z = (2·589824/1685+18) ε / (.5−36ε)
    e_u = (2/3)(1+5/4) ε / (1/12−ε)
    e_p = e_z+2e_u
    e_λ = (4932e_u+1023e_z+147456(1+36·.020)ε/(.5−36ε))/248

This is a precision target. The data contain no assumed sample count.

## How the calculation was checked

For the two messages use the exchange on the nine colours. Write permutations as products of transpositions S. An active turn sends ρ to \((\rho+S\rho S+i[S,\rho])/2\). Equal charges make the electric phase common. To average a tag together with its own test, contract the second moment \((I+S)/12\) with the swap at detection. Subtract \(I/9\) for a send blank. The extra contraction index carries no physical signal. Each closed colour loop gives a factor three. Integer real and imaginary parts and a common denominator suffice. The response is affine in each of p and λ separately, so their four corners determine the whole family.

The [independent replay](test_live_tags.py) propagates explicit three-colour matrices and sums the input basis labels. The first and second joint returns agree within \(2\times10^{-13}\) on the tested controls. The inversion test also mixes settings and changes both gains. An isolated one-percent error in the second blank return fails the predicted final answer. Lean checks the algebra given the measured coefficients.

## 2b · Clock interpretation

The send, turn and return spacings are each five of the respective observer's records. D counts eleven between each launch and response. The corresponding [two-clock statistics](../row_26/clock_balance.md) on this schedule have no source shift. Waiting for an active contact contributes to those counts. Equating half of eleven to a proper range would require independent propagation and turnaround calibration. This experiment supplies a live source comparison, including the effect of a known reset. No elapsed time is inferred from the causal order. The metric comparison on the same proper region remains open.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_27.live_tags` from the repository root.
