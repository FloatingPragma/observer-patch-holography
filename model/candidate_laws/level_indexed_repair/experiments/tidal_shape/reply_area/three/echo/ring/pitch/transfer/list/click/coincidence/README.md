# A work measurement of two pulses arriving together

**2a and 2b · Bounded Level 202, seven workers, opening 1486.** In one continuing history 21 and 3 independently choose whether to send a payment early or late. Observer 19 can tell whether they arrived together at 8 by comparing the cost of a purchase in two settings. The comparison works when the senders repeat their choices. A control changes two answers while leaving every entry at 19 unchanged.

[First trials](books.json.gz) · [Further orders](held.json.gz) · [Changed choices](cross.json.gz) · [Native purchases](acquire.py) · [Reader and replay](read.py)

## What 8 sees

On its own [intake clock](../passive/README.md) 8 receives one payment from 19 every time. In a window of two intakes it also receives one payment from 21 and one from 3. Call the first intake early and the second late.

In the first two trials on each priority we used the four choices in two different orders. Within each pass, compare the two aligned cases with the two opposite cases. In either set, **each channel alone gives the early and late patterns equally often**. The joint timings differ. This statement covers the two arrival bits per channel. Longer source histories can carry other distinctions.

| 21 | 3 | Saving A | Saving B | After restoring A | B minus A |
|---|---|---:|---:|---:|---:|
| Early | Early | 1 | 1 | 1 | 0 |
| Late | Late | 0 | 0 | 0 | 0 |
| Early | Late | 0 | 1 | 0 | 1 |
| Late | Early | 0 | 1 | 0 | 1 |

At A, aligned trials save half a grant on average and opposite trials save none. At B the aligned average stays fixed while opposite trials save one. Giving the four choices equal weight is part of the experiment. A single reading at A or B leaves some choices tied.

## How 19 measures it

Give 19 an opening deposit of 2,400 units above its resident. On disposable copies after three successive full turns of its own doors, hold the other workers. Ask 19 for 2,400 more payments and supply the remaining shortfall at the first refusal. Denote the successive fresh prices by $a,b,c$. The first saving is $3+a-b$ since one more turn costs three payments. For the first pair of early pulses the prices are 546, 548, 551. After both intakes **all choices** give the same saving $6+a-c=1$. The price advantage is temporary.

The first price in A, B and restored A is taken after 19’s issue 642, 1,071 and 1,560 respectively. Advance 102 issues for each new pair in a pass. Each expected price at the start of a pair increases by 86 over the previous one in that pass. Observer 19 needs its own issue ordinals, the matched order of trials between settings and the purchase results. The decoder does not use the launch choices or 8’s records.

## Why the test works

At A the next three doors at 8 pay 21, 3, 19. Its opening intake in the window pays 19 only if both extra payments arrive early. At B the next three doors pay 3, 19, 21. One early payment now suffices. Four issues in total at 8 send exactly one return to 19 in either setting. This is a classical relative timing measurement. The two alternatives remain readable at 8. Neither quantum interference nor a conversion to physical energy follows.

On the [original seven-worker ring](../README.md), give 3 a single unit at its own receipt 63. After the first pass give 21 two at its receipt 188. After the second give 3 two at its receipt 268. Each sender uses its own receipt counts 112, 192 and 283 for the first pair in each pass. The following three pairs start at increments of 19 receipts. Independently at each sender give two units either at that intake or just after its next issue. The late choice uses the original payment to fund that issue. The only difference is when the two units arrive.

The count from the seven original books shows why these local triggers stay aligned. Over each 34 intakes at 8 the two senders each receive 19 payments, 19 collects 16 returns, and all six ordinary workers return to their original doors and pending counts just before new funding. Their books keep growing. The laboratory supplies the choices, order and receipt triggers. The replay verifies all grants from local records without assuming a common time unit.

## What has to be repeated?

On **22 further orders** under each priority, the price difference predicted all **176** held comparisons at 8. These are permutations of the original four choices. Both service traversals agree. The independent replay checks every signed payment against its matching receipt or collection.

For a control, exchange late–late with early–late in the first and third passes only. Keep the middle pass fixed. All four input combinations and the individual frequencies remain. At 8 two of the initial four alignment answers change. Observer 19 has the exact same signed book and all 36 prices in both experiments, under either priority. The correspondence between the repeated choices is an essential experimental premise.

Run `python3 -IBS read.py` to verify the records and `python3 -IB acquire.py` with the native dependencies to repeat the releases and purchases.
