# A two-home test of what fixes the entropy coefficient

**The same settled histories admit three coefficients.** This
retrospective test removes the third observer from the
[original measurement](README.md). No changes to the repairs
or new histories are involved. The receiver can choose to
preserve the sender labels. That choice matters.

## 2a · Two local replies

Use the same bit questions, preparations and sign balance as
before. At 0 let X be the ±1 answer. At 294 let Y be the ±1
answer on arrival and the local fair winner on 6 otherwise.
The previous reader used that winner as the entire comparison
on nonarrival. Here 0 always supplies its own bit, so the
product on those trials can change. The winner on 6 is fresh
given both choices on 5. Thus $E[XY]=qd^2=b$ again. Balanced
preparation signs make the individual replies fair.

## 2b · Compare before and after removing the sender labels

Reverse the sign at 294 on the test arm, keep it on the reference
arm, and mix the two arms equally. Give the receiver the number of
positive replies. Zero and two each specify the ordered pair. One
leaves two possible completions. Its probability is
$f=1/2+(b-b_0)/4$ since the mean oriented product is $(b_0-b)/2$.
The two extreme counts have probability $(1-f)/2$ each.
At matching settings all four ordered pairs have probability 1/4.
Then for this four-word register

$$
 K=f\ln2,\qquad S+K=\ln4-D_{\rm KL}(\mathrm{Ber}(f)\parallel\mathrm{Ber}(1/2)).
$$

The derivation gives half the earlier coefficient at both sizes.
Retaining both names leaves a single completion for every ordered
report, so K is identically zero. These values follow from the
multiplicities of the information presented to the receiver.

| Report | Multiplicities | Predicted coefficient times $L^2$ |
|---|---|---:|
| Original three-home question | 4,1,1,1,1 | 0.006895 |
| Number of positive replies | 1,2,1 | 0.003447 |
| Two named replies | 1,1,1,1 | 0 |

[The counts](pair.json) come straight from the [reader](pair.py).
Each row includes every history in the corresponding panel.
Neither the arm nor the preparation sign is retained in the
coarse alphabet. They remain available for the audit.

| Setting | −− | −+ | +− | ++ | Split fraction | Forecast |
|---|---:|---:|---:|---:|---:|---:|
| Smaller | 104 | 88 | 96 | 96 | 184/384 | 0.500078 |
| Larger | 103 | 86 | 94 | 101 | 180/384 | 0.500371 |
| Unswitched | 43 | 39 | 56 | 54 | 95/192 | 0.5 |

These counts show that every completion occurs. They cannot resolve
the small predicted differences. The calibrated coefficient is
conditional on the question asked. A gravity argument needs an
independently defined boundary of accessible records, such as what
can reach a named home by a measured clock deadline, and a reason
that permitted relabellings leave its physical predictions unchanged.
Erasing information after delivery supplies no such reason.
