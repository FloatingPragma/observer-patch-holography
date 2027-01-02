# Either launch pays the last job. Both together fail.

**2a · OW-03 and OW-30 · Level-indexed repair v0.1.** D can test whether two independently measured signs differ. Seven fixed requests suffice. No one chooses a request in light of an earlier answer. The result rules out every mixture of the two single-launch responses. The actual payment order explains it with ordinary classical memory.

[Predictions before the native tests](PLAN.md) · [Receipts and refusals](requests.json.gz) · [Acquisition](acquire.py) · [Check](check.py)

## One job at D

Begin with [opening 3](../../TURN_PAIR.md). At its ninth receipt X (65176) can make the early launch, at its twelfth the late launch. Each launch gives X then H (65165) a chance to pay from existing holdings. Allow neither, either or both. Leave the release undriven until U (65180) receives its fifth payment from P (65157). After that intake, on a copy, hold ordinary service. Each letter below gives the named buyer one chance to pay. C is 65183 and D is 65178. Give no grants. Keep only whether D pays on the **last** request.

| Launch | DCDXDCD | DD | DDCXDCD | DDCXCDD |
|---|---:|---:|---|---|
| Neither | 0 | 0 | Refusal | Refusal |
| Early | 1 | 0 | Pays C | Refusal |
| Late | 0 | 1 | Pays Y (65163) | Refusal |
| Both | 1 | 1 | Refusal | Refusal |

Each column uses a fresh copy. Comparing neither and both against early and late, each of the first two columns gives one yes and one no on either side. The third column gives two refusals versus two payments. The last column swaps just the fifth and sixth opportunities. This is a complete four-setting comparison. No weight is inferred for a launch.

## What is excluded

For early and late bits $a,b$ the relative response has the sign representation

$$
p_{ab}=\frac{|(-1)^a-(-1)^b|^2}{4}.
$$

An account where the double chooses one single and keeps its response predicts a payment with certainty for **any** choice probabilities. More generally any additive single-channel model $p_{ab}=f(a)+h(b)$ gives zero for $p_{00}+p_{11}-p_{01}-p_{10}$. D measures $-2$. The largest error on the four probabilities must therefore be at least $1/2$, attained by a constant half. These are conditional deterministic responses under the specified preparations. The argument uses no random preparation or Born sampler.

A classical interaction survives. From the opening and signed records at P5, C can spend nothing, X can spend $2+a$ and D can spend $1+b$. C's next recipient is X for $a=0$ and D for $a=1$. X will pay C. D faces 65173, C and Y in order.

1. D pays 65173, then can pay C just when $b=1$. C spends that payment if present.
2. X pays C. D can now pay Y only if C sent the earlier payment to D, which requires both launches.
3. C spends X's payment. Its rotating door pays D exactly when $a$ and $b$ differ. D now has one job or none.

This also explains why changing order matters. The two signs describe an operational comparison. No inference of uniquely quantum interference or a free particle clock follows.

**Minimality.** Allow a fixed list of requests to any of U, C, X, H, V, Y and D, with everyone else only receiving. No added funds or interposed free steps. Read only success of the last request. The checker evolves all four preparations together. Equal tables of seven spendable counts and doors give identical future answers, so a shortest successful list never needs a table reachable earlier. There are 1, 4, 12, 26, 51, 88 and 145 new tables at lengths zero through six. No shorter list gives the relative bit or its complement. At length seven only DDCXDCD and DDCDXCD work. We mounted the former.

## Transfer to the free releases

Use the [two full-turn bills](../portable/README.md) at P5 and P6 on separate copies. Give a bill of six sign $+1$ and five sign $-1$. Predict a final payment in DDCXDCD just when the signs differ. The measurement at P5 need not have access to the P6 bill. We compare the answers afterwards.

| Preparations | Stops | Last payments | Correct decisions |
|---|---:|---:|---:|
| Twelve launch instructions on opening 3 | 96 | 48 | 96 |
| All 96 passive openings | 768 | 40 | 768 |

Both placements, both intake priorities and both stops are included. The placements repeat designs and the no-launch case is shared. On each passive panel the detector pays on the five quarter-turn openings and refuses on the 91 others. **DDCXCDD always refuses**, on all 864 stops. A further retrospective result gives the direction. On every success, D pays C when the current bill is five and Y when it is six.

The first two columns separately recover the current and other bill deficits below six on the launch panel, exchanging roles between P5 and P6. Their joint answer misses on **63 of 96** passive openings at either stop in every panel. Only the relative test transfers as stated. The launch bills follow by balance from the old purchases. The passive bills were measured. We selected the schedules and calculated the predictions on archived prefixes before taking new readings.

Run `python3 -IBS check.py` here after the [price check](../portable/check.py). It checks the native tickets against both endpoint books, the refusal conditions, the matched price stops and the finite search. With NumPy and the native controller, `python3 -IB acquire.py` checks every original book through clearance and repeats the requests byte for byte.

[Replay the seven requests in the Collider](https://ldc.floatingpragma.ai/?view=openwave&experiment=relative-jobs)
