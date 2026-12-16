# How much can changed history frequencies pay for?

**At least 79 extensions of one old word** would be needed to
cover even the F gain left after granting a separate full bit. This
uses the more sensitive of two tested delays and grants an arbitrary
completion table for each comparison. At either fixed delay one common
table cannot cover both gains.

[Exact minimum counts](history_budget.json) · [Calculation](history_budget.py)
· [Checks](test_history_budget.py)

## 2a · Keep the two old letters

On the [same full-support pairs](exterior_pair.md), holder 1370901768
keeps its label before B and after one or five continuing writes.
Leave all intervening visits unmeasured. Include all four strings.
This is a simulated follow-up on Level 202 entry 1235, release
`20261203-electric-seams-v1`, manifest SHA-256
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.

Let c(w) count the possible distinguished extensions of old word w
under a fixed instrument, including at least one for each word.
Each complete transcript has a positive semidefinite effect E on the
admitted launch space. A faithful launch
gives positive probability exactly when E is nonzero. Thus **counts
cannot change** between these launches, even for an adaptive instrument
fixed across arms. Their frequencies can.

Write p₀,p₁ for old-word probabilities and Jᵢ for the mean of ln c(w).
With 1 ≤ c ≤ K, the largest possible J₀−J₁ is TV(p₀,p₁) ln K.
Indeed assign K to the words losing probability and 1 to the rest.
This is sharp over abstract tables. In order 00,04,40,44 the change
p₁−p₀ is δ(1,−1,−1,1)/2, where δ is the repeat-rate change.
Thus TV=|δ|. At five writes the two signs are opposite. Every common
table pays in opposite directions or pays zero on both.

| Writes | Pair | δ | Maximum loss at K=2, nats | Least K for ΔS | Least K for ΔS−ln 2 |
|---|---|---:|---:|---:|---:|
| 1 | F | +.00627322 | .00434826 | ≈9.51×10⁶³ | ≈9.81×10¹⁵ |
| 1 | −V₀ | 0 | 0 | impossible | impossible |
| 5 | F | −.05292258 | .03668314 | 38,342,524 | 79 |
| 5 | −V₀ | +.01302985 | .00903160 | ≈6.87×10²³ | 6 |

For a required loss g>0 the minimum is ceil(exp(g/TV)). The code
certifies each integer by bracketing the logarithms at 512-bit precision.
The gains .92413787 and .71516712 nats are the reconstructed full
entropy changes. The last column grants an **independent** one-bit loss.
If the extra binary answer itself belongs to this same instrument, its
completion count obeys the tighter K=2 bound. For measured rates add
both TV error allowances before multiplying by ln K.

## 1 · A stronger constraint on the actual guide

For a fixed last letter the repeat branch fills all ten terminal
dimensions while a changed letter reaches only six at one write and
eight at five. The [test](test_history_budget.py) checks the integer
ranks of the old-word effects, equal to the ranks of their branch maps.
Faithfulness makes the support after the reading exactly the range of
the map. Hence a continuation acting on the guide with no access to
the first letter or residual apparatus memory must admit every extension
of the changed branch on the repeat branch too. This forces J₀−J₁ ≤ 0
when δ≥0. For three more successive sharp readings the actual counts
are seven for **every** prefix at either delay. The loss is then zero.

**2b.** A fixed-volume ceiling on S+J would require ΔS ≤ d₀+d₁+J₀−J₁
with reference deficit d₀ and excess allowance d₁. These comparisons
test only the proposed exterior terms. Regional entropy, volume match,
ceiling and the physical area interpretation require separate evidence.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.history_budget` from RER.
