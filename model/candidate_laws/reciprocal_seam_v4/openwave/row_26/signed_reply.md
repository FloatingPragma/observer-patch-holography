# A signed response from two runs at H

**At the same GH price and parity entropy, H distinguishes opposite responses to the next GI contact.** The difference between two match rates predicts a three-holder comparison on fresh copies.

[Calculation](signed_reply.py) · [Exact readings](signed_reply.json) · [Operator tests](test_signed_reply.py)

## 2a · Measure the response

Use the [same release, nine holders, marks and product lotteries](temporal_edge.md), Level 202, release `20261203-electric-seams-v1`, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. These are simulated follow-ups. H compares its names at marks 2 and 7 in the same random basis. Return a fresh uniform colour at H and replace D before its next DG. Keep all trials. Use m with I untouched and r with I replaced by a fresh uniform colour before GI at 3. On separate copies measure the HI odd rate t at 2 by the same four-basis identity.

Write X,Y for swaps GH,GI and s for GH odd at 2. The initial derivative of GH odd under a GI turn exp(−iθ P_odd) is

    χ = −i ⟨[X,Y]⟩/4 = −8(m−r) − (t−1/3)/2.

Indeed the registered turn θ=π/2 leaves GH odd (s+t)/2+χ. With I reset this becomes (s+1/3)/2. Each remaining fresh turn, DG and GH, halves the contrast. Thus H's match is 1/3 minus one eighth the excess of the post-GI odd rate above 1/3. The first H reading can be deferred through GI. This argument holds for any input triple at 2 under the stated replacements. No fractional turn is applied.

## A held product at 2

Use the [three local settings](action_flow.md) in **H,G,I** order. Average the product T of their X,Y,Z outcomes including zeros. For the hidden lottery the triple at 2 is I/27 plus (1−3p*) i[X,Y]/108. The commutator with its factor i has squared Hilbert–Schmidt norm 48 and trace against the product setting 4. Thus T=−χ/3 on this family. The [calculation](signed_reply.py) independently propagates the input pairs to this product reading.

| Launch | m | r | t | χ | T |
|---|---:|---:|---:|---:|---:|
| Ordinary p=1/6 | 65/192 | 65/192 | 1/3 | 0 | 0 |
| Hidden p*=5/24 | 65/192 | 1/3 | 1/3 | −1/24 | +1/72 |
| Ordinary p=1/2 | 63/192 | 63/192 | 1/3 | 0 | 0 |
| Hidden p*=11/24 | 63/192 | 1/3 | 1/3 | +1/24 | −1/72 |
| Balanced | 97/288 | 1/3 | 5/18 | 0 | 0 |

The balanced control keeps the hidden lottery's 2:1 weights for GI and HI but sets **both** initial odd rates to 1/6. Ignoring t would report −1/36. With match errors at most ε each and t error at most b, the χ error is at most 16ε+b/2 under exact gain and resets. Less than 1/24 resolves the two opposite signs relative to zero. No sampling precision is claimed.

The hidden arms both give s=1/3. Their GH exchange actions have opposite slopes (π/2)χ per GI phase radian. This separates a response from the static entropy reading. Identification with a physical strain, work or gravitational stress remains open.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.signed_reply` from the repository root.
