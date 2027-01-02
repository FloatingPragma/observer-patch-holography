# A supplier can predict the next reading on another clock

**2a and 2b · OW-03 and OW-30.** At its first intake 65178 can already tell whether 65180 will hear from companion 65183 at the following intervening mark. The supplier counts its receipts. One means no and two mean yes. The prediction holds at all **2,560** tested stops, including the corresponding workers on complete Level 5. An [intervention](transfer/README.md) changes the next reading by giving the supplier one more grant and then leaving ordinary service alone.

[Forecast](PLAN.md) · [Signed offers](offers.json.gz) · [Native replay](acquire.py) · [Reader](read.py) · [Ordinary releases](../../../../../independent_time/README.md)

## What the observers can tell

Compare the left reader with the centre or the centre with the right. At the kth primary intake the near reader records whether its companion paid, giving bit $x$. The far reader records the corresponding bit $z$. At its following intervening intake the far reader will record bit $y$. The forecast concerns that next mark on the untouched release. No common time or offer is required to read the incoming payments.

| Mounting and arm | Near reader | Supplier B | Relay C | Far reader U |
|---|---:|---:|---:|---:|
| Bounded Level 202, first | 65266 | 65178 | 65183 | 65180 |
| Bounded Level 202, second | 65180 | 65158 | 65153 | 64128 |
| Complete Level 5, first | 1576 | 2032 | 2039 | 2034 |
| Complete Level 5, second | 2034 | 2046 | 2041 | 2018 |

Consider the first arm on Level 202. Keep the other launches unchanged. With no launch at U and with an opposite launch there, U hears its companion at the first primary mark. Even U's and C's entire post-release pages up to this point are identical. B's earlier issued payments agree too. Then B receives one payment on the blank and two on the opposite launch. Only in the latter case will U hear from C again at the intervening mark.

The checker repeats the prefix comparison at appointment 1 for both values of $z$ on each arm, mounting and scan. The first incoming group at B distinguishes the alternatives. This claim concerns the three local payment records after release. Other records or knowledge of the preparation can give the answer earlier.

## Follow the payment

B spends down to its reserve. In the next issue group it pays the buyer W, then pays C if it can. Two immediate requests on a separate copy reproduce exactly the issue group on the unmodified run. Call the success of the second request $v$.

C starts with nothing spendable. It receives one from its third neighbour, $z$ from U and $v$ from B. With the observed door order it must spend $1+z$ on the other two neighbours before reaching U. It therefore pays U exactly when $v=1$. The matched transfers prove $y=v$ on these records. This also explains why the far reader's **current** companion bit alone fails.

On Level 202 the [blank timing comparison](../../../dates/README.md) places B's intake, C's next intake and U's intervening mark at $0,T/4,T/2$ relative to U's corrected primary date. Here $T$ is one primary interval. There are 1,536 paths to check. Both payments occur on 768 and neither occurs on the rest. On 384 of the active paths one handling signature is missing from the blank. Other payments fix both endpoint dates independently. These durations include handling and flight under the stated timing hypothesis. The calculation does not time a newly funded copy.

## Why a minimum bill can see a phase difference

The [32-payment minimum](../README.md) is $17-xy$. The [blank control](../reference/README.md) exposed the error in replacing $y$ by $z$. The two are equal on the original first/opposite launches.

* On the 54 remaining launch triples the revised forecast gives **2,160 of 2,160** new prices. Using the far primary bit instead misses 600. The original ordinary books were available. These are new purchases, with the purchase rule and prediction fixed locally before acquisition.
* With $x=1$ the buyer can infer $y$ from the bill. With $x=0$ both answers cost 17. Asking B twice works for either value of $x$.
* Hold the third launch and far primary bit fixed. Pair four trials with $x=y$ against four with $x\ne y$. Each observer's launch frequencies and the joint table of the two primary bits agree. The bills total **66 against 68** in all 320 matched comparisons. The two lists differ in the relation between one primary and one intervening bit. An ordinary stored payment explains the result. The comparison supplies no interference test against that explanation.

## What can the first comparison predict?

Use just U’s first primary bit and the result of B's second request on a copy. If equal, complement both bits on every subsequent primary interval. If different, repeat the pair. This existing recurrence predicts **4,096 of 4,096** later signs on untouched releases, 3,456 on the 54 additional launch triples. It uses appointments 2–6 on Level 202 and 2–4 on Level 5. The recurrence was known from the free records. The new result is that an independent local purchase supplies its second input before U records the sign.

This establishes a delivered signal and a limited clock comparison. A classical relay predicts the same signs. Neither the identity of a free matter mode nor an energy scale follows. The [energy comparison](../BOUND.md) and [alternative harmonics](../../../page_sum/README.md) explain why the OpenWave rows remain conditional.

Run `python3 -IBS read.py` and `python3 -IBS ../../../dates/read.py` here. In the native environment `python3 -IB acquire.py` repeats the 256 releases and compares all purchases and controls byte for byte.
