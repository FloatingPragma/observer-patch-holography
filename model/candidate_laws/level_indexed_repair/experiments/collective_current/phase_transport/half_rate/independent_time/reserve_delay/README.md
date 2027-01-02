# Can another observer tell that D waited?

**Level-indexed repair v0.1 · 2a and 2b.** D needs three receipts to pay twice. In one preparation A pays D before the other two payers. In another all three pay together. Reversing the receiving priority separates those cases. If directed response delays repeat except on one payment, the books identify the payment and give its excess as **D's own first gap**. No opening payments enter the gap calculation. The final law and proper time remain open.

[Plan](PLAN.md) · [Native releases](acquire.py) · [Settled books](books.json.gz) · [Exact reader](read.py) · [Error certificates](certificates.json)

## 2a · What D can distinguish

Use [passive opening 84](../PASSIVE.md), counting from zero. Keep the four labels. D starts empty or with one unit. Leave A's hand alone or turn it forward once. Change nothing after release. Run both priorities on the complete Level 5 sphere and on two bounded Level 202 patches with opposite scans. These 24 releases settled. The six original controls reproduce the earlier archive at all 166 enrolled stations. The patches repeat a design and give no independent sampling error.

The [plan](PLAN.md) names the five observers on each mount. Read a maximal run of receipts as one intake and call the payments that follow its response. The table gives D's first intake when empty. D then pays A and C in that order. The three senders' own books put A's payment in its first response before the turn and in its second after the turn. C and Q pay in their second responses either way.

| Preparation | Ordinary priority | Reversed priority |
|---|---|---|
| Original, all mounts | A C Q | A Q C |
| Turned, Level 5 | C Q A | A Q C |
| Turned, both Level 202 patches | C A Q | Q A C |

**The ordered prediction failed on both patches.** We selected the comparison on Level 5, where the reversed first five entries match exactly, including marks. On Level 202 they change from `36 3 5 32 33` to `3 36 5 32 33` in decimal. A and Q have exchanged rank in the installed priority. The turned order failed in both priorities. Restoring D's unit gives an intervening payment back to A before C and Q in the original preparation. After the turn D receives all three and pays A, C and Q.

Under [ordinary service](../../../../../../SPEC.md#opening-and-service), D keeps its last unit. One receipt into an empty D leaves nothing to pay. Two or three receipts in a visit make D answer at the next opportunity. In each subsequent exchange at most three units arrive and D can pay them all. Reversing priority within each visit preserves the set received and the outgoing payments here. The reader verifies all paired matches and payer sets in the panel. Among those intakes only the original empty D's first intake fails to reverse as a whole. A stays first while C and Q exchange places. Thus A paid in a separate, earlier visit. The full reversal after the turn puts all three in one visit. A silent visit leaves no book entry. Counting idle visits or assigning them elapsed time requires more information.

In five of the six original empty releases D can see two visits from its own book alone. Its first three incoming slots are 2, 0, 1 on Level 5 under ordinary priority and 1, 0, 2 under both priorities on both patches. A single visit lists slots in increasing order. The reversed Level 5 order 0, 1, 2 shows the converse fails.

## 2b · Timing without a shared start

Use the [response comparison](../RESPONSE_CLOCK.md) on the 41 stations in the plan. Match each payment to its receipt by directed contact, ordinal and label mask. Keep matches within the first 24 intakes at both ends, including opening payments where present. Keep outside payers in each intake. Use the paired priorities once. Let $B(u,i)$ date the first payment in response $i$ at $u$ and use index zero for an opening payment group. Give each directed contact an unknown positive duration $L_{uv}$. For a payment from group $i$ received in intake $j$, write

$$
r=B(v,j)-B(u,i)-L_{uv},\qquad T=B(U,2)-B(U,1)>0.
$$

Omit all three matches into the empty D's first intake. Assume $r=0$ on the other matches. Exact elimination in each release forces the following results on all three mounts. No service dates or simultaneous arrivals enter the equations. The match identities and response numbers are known here. The prediction concerns the constraint on their relative timing.

| Empty D | Residuals for A, C, Q | First two gaps at A, each |
|---|---|---|
| Original | $T,0,0$ | $2T$ |
| Turned | $0,0,0$ | $T$ |

The residual prediction transferred. The gaps at A are a further check selected after inspection. Since $T>0$, one constant duration per contact cannot fit all the original payments. With opening groups excluded, the original A equality **in U intervals** no longer follows in one release. Both C and Q equalities and all three turned equalities survive.

### D can use its own gap

Write $G_u=B(u,2)-B(u,1)$. In the original empty release A's second payment to D goes from A's second response to D's second intake. If this later payment has the ordinary delay, subtraction gives $r_A=G_A-G_D$. The retained matches imply $G_A=2G_D$. Thus **$r_A=G_D$** even without opening payments. The reader tests this at cutoffs 13 and 14, with and without opening payments, keeping the three original omissions. It first follows at 14 on every mount. Earlier windows contain subsets of the same equations. This is a relative comparison internal to one release.

### Which match is exceptional?

Suppose at most one match may have a different duration among all contacts through intake 24, including opening groups. No one needs to specify the location. Two [signed sums](disjoint.json.gz) each express $r_A-G_D$ using **disjoint sets** of other residuals. The reader verifies both by exact fractions. The first uses no opening group and no match into D's first intake. The second may use both. If the exception lay anywhere else, at least one sum would vanish, and $r_A$ would vanish too. This would give $G_D=0$, contrary to strict order. The assignment below attains the single exception at A's first payment into D. The proof of uniqueness uses the larger window and permits opening groups.

The two sums have absolute coefficient totals 39 and 67. If every ordinary match has discrepancy at most $\epsilon$ and at most one match is exempt, an exemption elsewhere requires $G_D\le 68\epsilon$. For the preselected three omissions the first sum alone gives $|r_A-G_D|\le39\epsilon$. These bounds require a common unit and a bound on response variability. They do not measure that variability.

**Positive realization.** Give the original empty A to D match into intake one a length of 192 and all other matches 64. The reader assigns local dates with at least 32 between consecutive responses and $T=128$ through 40 intakes. Place later payments in a response one and two units after its start. Place each intake in order within the preceding three units. Every matched payment precedes its receipt. This is a feasibility witness in arbitrary units on the retained panel. Its strict slack also allows a small perturbation along any direction left free by the equations.

**Sensitivity.** Each [certificate](certificates.json) lists sender, sending group, receiver, receiving intake, numerator and denominator. Form the signed sum of the retained equations with those rational coefficients. The reader verifies that it gives $r_A-T$ in the original preparation and $r_A$ after the turn. The sums of absolute coefficients are 54 on the sphere and $887/16$ on each patch before the turn, and 14 everywhere after it. Thus deviations at most $\epsilon$ on each retained match give $|r_A-T|\le 56\epsilon$ before the turn. Fitting every match including A to this precision would require $T\le 57\epsilon$. This is a deterministic bound. The books do not supply a measured error in seconds.

## Which assumption does the work?

Allow the duration to depend also on the receiver's full unordered payer set. In a single original release D has no other three-payer intake in the 24 groups. None of the three target equalities follows. After the turn only the A and Q equalities follow.

In an exploratory comparison share those durations across the four preparations **on one mount**, with separate dates for each release. Exclude all opening groups. Withhold the three inputs to the first empty response in both empty releases. Use the resident controls normally. The equations now force the four U intervals equal. At 24 groups all six residual predictions follow on Level 5. On each patch the original A comparison remains free. At 40 groups all six follow everywhere and the first two A gaps again have the ratios in the table. The larger window was chosen after inspection. This inference assumes transfer across preparations.

**A counterexample on the same records.** Allow the A to D duration for a full three-payer intake to depend on whether A is making its first response. Only the original empty target has this combination in the four preparations through 40 groups. Set that duration to 192 and every other duration to 64. The same positive dates now fit with zero extra residual everywhere. The observed separation of visits survives. A physical duration needs an independent calibration of this case.

The [matched first-response test](MATCHED.md) gives A and D the same two prefixes while changing when C and Q pay. It checks which comparison survives when every sender gets its own first-response delay.

The [two-witness comparison](RETURNS.md) then drops all duration assumptions and predicts which reply A records first from two neighbouring books.

## Reproduce

Run `python -IBS read.py` here. To compare every book with a fresh native run, use `python -IB acquire.py` in the [passive release](../passive_run.py) environment. This uses the reference service kernel directly. The archive keys give level, scan, priority, resident and turn in that order. The decompressed JSON has SHA-256 `351ffd146288f93ca0395b0859ed37d57943eb6d182b0fe222d0ae560c6fd8a4`. No scheduler reading serves as a clock.
