# A neighbour reads the strength or the relative phase

**2a and 2b · Level-indexed repair v0.1 · OW-03 and OW-30.** H uses two delivered counts of L's receipts to decide whether to pay W early. With the strength instruction W gives the same answer for both phases. With the phase instruction W tells them apart. W checks the order of two payments. The switches and launches are laboratory choices. Repair supplies the counts and payments.

[Two instructions](phase_power.py) · [Observer books](phase_power.json.gz) · [Phase comparison](phase_pair.py) · [Other preparations](phase_tables.py) · [Other priority](phase_gate.py)

## What W sees

On either bounded Level 202 patch call 65165 H and 65166 W. A left circuit L, read at 65266, and a middle circuit M, read at 65180, have disjoint sets of seven stations. Use [six-stripe preparations](TRANSFER.md) 4–7 in [enumeration order](design.py), with incoming priority reversed. The third circuit receives no launch. Give M the first launch. On L use the first launch, no launch or the opposite launch. Each launch is two ordinary payments using existing stock. No grant follows.

Check the sign by counting issues following successive intakes at each circuit reader after removing launch contacts. The first launch gives **1, 1, 2, 2**, the opposite **2, 2, 1, 1**, and no launch **2, 1, 2, 1**. The active signs have the same total work and differ by two groups. The [reader](phase_power.py) checks two repeats in the free continuations. On table 6 of the complete Level 5 sphere the eighth left count after a first launch is 1 instead of 2. The first seven still agree.

A payment carries the latest L receipt count in its signed past. H keeps the greatest delivered value. Call the value at H's receipt $k$ $F_k$. In the [reference reader](../../../../../reference.py) this is the other reader's clock. H uses $D=F_8-F_6$. The blank gives the reference 3. In all 24 groups of three preparations, H's own 14 signed entries through the decision agree within each group. The two delivered counts carry the distinction.

| L relative to M | $F_6$ | $F_8$ | $D$ | Strength instruction | Phase instruction |
|---|---:|---:|---:|---|---|
| Same | 1 | 3 | 2 | Pay | Wait |
| Absent | 0 | 3 | 3 | Wait | Wait |
| Opposite | 0 | 4 | 4 | Pay | Pay |

**What did H measure?** Compare L's free book. With M's first launch fixed in all 72 cases, H skips the end of an intake at L receipt 2. In the matching case $F_6=1$ counts L's receipt of the launch itself. It reaches H via [W's payment](UPSTREAM.md) on W's entry 11. The next mark that H gets is the end of L's second free intake. The two intake sizes are (1, 1), (2, 1) and (2, 2) respectively. Their sum is exactly $D$ in every case. This difference counts receipts since the launch receipt or, when $F_6=0$, since opening. L's next issue groups pay for exactly these two intakes.

Start two continuations from exactly the same local stop. For strength, H pays immediately if $(D-3)^2=1$. For phase, H pays immediately if $D>3$, equivalent to $F_8=4$ on these cases. Waiting lets ordinary service proceed. Both continuations run to settlement. H's next door goes to W. The early issue spends one unit. The arrival would still occur in ordinary service.

**W checks who paid on entry 14 of its own book**, counting issues and receipts. Its first 13 entries are identical for all six trials at a given mounting. If H paid immediately, entry 14 comes from H. Waiting puts another payer first only on the readable priority. The two payers on the patches are H and 65161. The checker matches both ends and verifies the swap of entries 14 and 15 against free service through settlement. Both arrivals lie in the same intake. A reader keeping only its size loses the bit.

* On tables 4, 5 and 7 W's entire signed strength book agrees between the active signs. On table 6 it first differs at entry 38, also in the free continuation. With the phase instruction the first difference is at 14 on all four. H already has the separating mark.
* With ordinary priority on the patches H would arrive first anyway. Entry 14 then gives the same answer even for the blank. The delivered $D$ values are unchanged. On the whole Level 5 sphere H is 1995 and W is 1998. The forecast that reversed priority would expose the choice there failed. Ordinary priority works, and the first strength difference on table 6 is at 23. A blank identifies which priority lets the other payer arrive first.
* All 72 releases across three mountings, four tables and two priorities give the indicated $D$. The two continuations per case give 144 reports, half with a readable channel.

For any common probability $p$ of including L, compare preparations that use only the matching sign when present with those that use only the opposite sign when present. In a readable channel the probability of H first at entry 14 under the strength instruction is $p$ for either preparation. Under the phase instruction it is respectively zero or $p$. This follows case by case. Repair supplies no distribution over launches.

## What if L receives both launches?

[Reconstruct the counts](reader_controls.py) on table 3 from the [signed payments](transfer.json.gz) under ordinary priority on both patches and the sphere, with R blank. With M first, adding **both** launches on L gives $(F_6,F_8)=(1,4)$ against the blank's $(0,3)$. Both give $D=3$. Neither instruction would separate them. H can do so using $F_6$ alone. The two counts together distinguish all four settings even though H's own signed prefix through receipt 8 is unchanged. The fourth case uses matched histories. The other three agree with the [stored readings](phase_pair.json.gz).

M's preparation matters. With M absent or opposite, the first, absent and opposite launches on L give $D=0,2,4$ on table 3. In the blank H now has $F_8=2$. The strength instruction would pay on the blank and wait on the first launch. The following test changes both signs and uses a different comparison.

## Is it relative?

Exchange both signs as a control. Bring back the third circuit R, read at 64128. Group consecutive incoming entries, closing each group on the next issue. Include the launch contacts. H tracks either L or 64772 on R, chosen before launch. All five source labels are disabled. All 166 signed books agree between instruments for each opening. Only the carried clock being read changes.

Let $l,m,r$ be $+1$ for the first phase and $-1$ for the opposite, read from the work counts. Write $A_j$ for the L mark at H at closure $j$. On the second bounded patch, reversed priority, all eight sign triples on all seven width-six tables and the width-four reference give

$$
A_4=[l=+1],\qquad A_5=3[m=+1]+[l\ne m],\qquad A_9=A_5+6.
$$

The remainder of $A_5$ on division by three changes when either sign flips, survives a common flip and recurs at $A_9$. H can act at receipt **7 plus one if its second entry was a receipt**. This selects the last arrival of group five on every tested triple. With R tracked instead, H sees four at that group exactly when $r=+1$. Its signed entries and R marks through group nine are unchanged by flipping L. The [128 trials](phase_gate.json.gz) include both the always-pay copy and free service at the same cut. Comparing the two at the payee exposes the decision in 64 of 64 trials on tables 4–7, 8 of 16 on table 2 and none on the other tables. For $m=-1$ the next payee is 64786.

## Which forecasts survived?

1. [486 releases](phase_pair.json.gz) on table 3. Test all 27 launch or blank triples with three reader pairs under both priorities on both patches and the sphere. Every 166-book comparison with the [prior archive](transfer.json.gz) agrees after including launches, stripping labels and accounting for priority. For the eight active triples, flipping L leaves H's complete R reading unchanged through settlement. On the patches the same holds exchanging L and R, and each circuit's seven signed books depend only on its own sign. On the sphere H's L reading eventually distinguishes the R signs. The initial search used paired launches. The triple forecasts preceded the native results.
2. The advances of the L mark at H from groups 5 to 7 and the R mark at H from 4 to 6 give $2+2lm$ and $3-mr$. The next two-group advance is the complement to six. On table 3 both repeat. The L comparison continues for at least eight such advances on the patches and three on the sphere. The R comparison gives at least thirteen and five. With M omitted the first L advance can be 6 or 0 depending on the L sign. With both omitted it is 3. A simple squared sum of the two launch amplitudes fails these controls.
3. The direct L mark at 64775 on R (2031 on the sphere) was predicted to advance by zero for equal signs and a positive amount otherwise from 5 to 7. The all-first launch gives two. At 7 to 9 a retrospective threshold above three recovers equality in all eight cases. The exact guess $3+2lr-mr$ misses the opposite, first, opposite preparation, giving six instead of four. Its complement works at 9 to 11 on table 3.
4. [288 further releases](phase_tables.json.gz) on the six other tables, ordinary priority, first patch and sphere. On **each** mounting the two H forecasts get 40 and 32 of 48 first advances. The direct L to R formula gets 24 of 48, its complement 30 of 48. We kept the misses. The fourth, fifth and ninth group rule was found on these data, then tested on the second patch with reversed priority. The two-instruction experiment was a further forecast with R omitted.

## Did priority supply the answer?

A fresh [service check](phase_power.py) stops at H's eighth receipt and compares pay and wait on **every** preparation, including the blank. W has 13 entries. Waiting lets [one ordinary half-service](../../../../../service.c) append both receipts in priority order. A [mounted payment](../../../../../experiments/particle_identification/propagation/ordinary_front/work/acquire.py) immediately appends H's issue and W's entry 14. The next ordinary half-service then appends just the other receipt at W. After this visit only W's signed page differs among the 166 compared on a visible channel. On a masked channel all agree. This also checks the unrealized outcome for each instruction.

**Does the swap measure time?** Let $h,o$ be the ordinary arrivals from H and the other payer. Suppose order follows arrival, the competing arrival stays fixed and H's flight takes the same time when its issue is advanced by $a$. On the readable channel waiting gives $o\le h$ and paying early gives $h-a\le o$. Thus $0\le h-o\le a$. Either end permits a tie.

The books supply no value for $a$. H issues on entry 15 in both cases. A common dating based only on H's identical signed prefix assigns the same issue date, hence $a=0$ in that convention. With the other assumptions this forces a tie. In all 36 paired preparations, reversing priority reverses W's ordinary order. If this leaves arrival dates fixed and both orders follow arrival, that comparison also forces a tie. The records alone establish an order at W. They leave open whether it tracks arrival times.

## What this establishes

The signed response $D-3$ reverses while its square stays fixed. A description using two opposite real amplitudes fits this measurement. A classical record of two bits also fits. On table 3 with M first these bits are $F_6$ and $F_8-3$, indicating the first and opposite launches respectively. Both choices can be evaluated on one H history. The two yes/no tests commute in that description. This is a physical second report at fixed strength. It establishes neither incompatible quantum measurements nor Born probabilities for two unresolved alternatives. A discriminating test must compare predictions beyond this joint table.

For OW-03, the [exterior timing comparison](TRANSFER.md) applies to the **ordinary-priority table 3** releases. The checker repeats the six-clock comparison through primary marks 3–9 on the patches and 3–5 on the sphere, assuming repeatable exterior passages at matched inputs and two previous turns. The active report needs only receipt order. Its two controller counts do not establish elapsed seconds. The launched phase has no independently measured rest energy here. For OW-30 these are discrete phase signs. A ranged wavelength, recoil and a held dispersion prediction on the same freely evolving mode remain open.

Run `python3 -IBS reader_controls.py` for the fourth launch setting and priority controls. Run `python3 -IBS` with each of [phase_pair.py](phase_pair.py), [phase_tables.py](phase_tables.py), [phase_gate.py](phase_gate.py) and [phase_power.py](phase_power.py) from this directory. For fresh native settlement use the law's Python environment without `-S` and add `--native`. Each script verifies the uncompressed archive digest. The native check compares the bytes before accepting the replay. Run `python3 -IB phase_power.py --intake` to compare the two service cuts directly.
