# A phase signal in a single payment

[Which terminal frequencies can the junction and two reference readings predict?](predict/README.md)

**2a and 2b · The final recipient sees the difference.** Observer 32674308 receives one payment. Changing the order at one gate takes the number of payments carrying mask 5 from **2 to 8 in 32 trials**. The observer's entire record agrees on each matched trial for the other seven detector choices, including the original population measurement Z. At the sensitive setting N, even knowing any two of the three incoming signals at the junction gives identical statistics. Their combination changes what gets paid.

| Placement | Junction | Return relay | Final recipient |
|---|---:|---:|---:|
| Complete Level 4 | 1028 | 1031 | 1024 |
| Level 202, widths five and six | 32674306 | 32674311 | 32674308 |

## How the detector works

Use the three facing pairs and [delivery paths](../layout.py) of the [quarter-turn experiment](../README.md). After preparation, grant two units to the selected member of each pair. Z selects the first member of all three and N the second. Once the payments start, ordinary service handles the entire measurement. The junction pays after its second and third receipts. The second payment carries the union of all three incoming masks. The return relay sends it to the final recipient.

At N the incoming masks are 5 or 7. The union is 5 exactly when **all three** are 5. The final observer counts this event on the first local receipt, keeping all trials. No source label, another reader's book or common duration enters that count.

| Preparation | Z, mask 3 | N, mask 5 |
|---|---:|---:|
| L+ | 2/32 | 5/32 |
| R+ | 2/32 | 5/32 |
| Equal mixture of L+ and R+ | 4/64 | 10/64 |
| M+ | 2/32 | **2/32** |
| N+ | 2/32 | **8/32** |

The [original turn](../device.py) applied to L+ gives the full exterior distribution of M+ at every setting. It leaves the entire exterior Z record unchanged on every matched ticket. Against the equal L+ and R+ mixture, only N distinguishes the preparations at the final recipient. The junction can also tell them apart at M. For each of the six settings mixing first and second members, the union always contains 7's three labels, whatever the product of the signs.

## A switch at the third branch alone

This further control runs on the native apparatus. Write the M preparation with the same 32 [tickets](../device.py) per sign. Let $a,b,c$ indicate which pairs have opposite signs. The third branch carries two instructions in advance, with splits $c$ and $c\mathbin{\mathrm{XOR}}a\mathbin{\mathrm{XOR}}b$. The other two branches retain their original splits. The extra instruction is supplied at writing. No branch needs to read a distant book during service.

After the same 18 writer payments, choose which relay pays first at the **third gate only**. Both choices use the same 15 preparation payments in different orders. The resulting second enrollment equals N exactly, including ticket multiplicities and first signs. This selects how to complete the source. It leaves open how a finished source could undergo a reversible phase operation.

For example, the Level 202 instructions with split code 5 and first-sign code 1 yield these complete hexadecimal books at N. The alternate order gives split code 1. The exterior records match [archived](../books.json.gz) trials `5107` and `1107`.

| Observer | Original order | Alternate order |
|---|---|---|
| Junction 32674306 | `2b 2c 28 3d 39` | `2b 2c 28 2d 29` |
| Relay 32674311 | `2b 28 3c 39` | `2b 28 2c 29` |
| Recipient 32674308 | `3b` | `2b` |

The junction's first two receipts and first payment agree ticket by ticket. So do the relay's first receipt and issue. The change appears in the third arrival, propagates through the return and reaches the terminal. At every setting except N the complete relay and terminal records match ticket by ticket. The opposite M and N signs give **6/32 and 0/32** mask-5 receipts at N. Mixing either pair of opposite signs equally gives the same distribution of **all** exterior books on every tested setting, also shared by the balanced Z, L and R pools. The private writers and gate histories are outside that comparison.

**Control for independent signals.** At N every pair of incoming signs gives the four combinations eight times each on M+ and N+. On archived copies of each M+ instruction count both choices of the third split equally, holding the first signs and the other splits fixed. The eight incoming triples now occur equally often. The terminal receives mask 5 on **8/64** trials. Z and the other six terminal settings still agree on every matched trial.

## What this establishes

On the five enrolled axes and both signs, exactly a quarter of positive product outcomes have all three signs positive. Thus the terminal's mask-5 frequency at N is one quarter of the positive N frequency. The analogous statement holds for mask 3 at Z. This calibration depends on the supplied orientations. A click is a physical consequence of the three payments. Interpreting it as relative quantum phase uses the [additional representation premises](../PROOF.md). The two terminal readings alone are weak enough to admit a joint classical account.

## Replay

Run `python3 -IBS read.py` here. The [reader](read.py) checks the digest, replays all 3,072 archived trials and prints the three addresses followed by the four N counts for L+, R+, M+ and N+. With the [native dependencies](../../README.md), run `python3 -IBu read.py --native`. This also forks the common writing before the gate choice and verifies all exterior records through settlement for 40 distinct writer programs × two gate orders × eight settings on each placement, **1,920 releases**. Enrollment weights reuse the matching records. The counts are exact for this census.
