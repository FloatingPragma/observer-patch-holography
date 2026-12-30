# Can a buyer distinguish a resting capture from the guide that delivered it?

Yes. On the Level 202 branch previously [weighed at B](../README.md), two buyers together could tell whether the original flight happened and whether B still held its payment. In a second experiment the same capture replaced one of seven fresh grants. Three of the resulting receipts can now be offered to a separate detector. A proposed half-unit charge and a whole-unit charge make opposite signed predictions for that preparation.

## Two buyers on one copy · 2a and 2b

A real launch ran from D (32674318) through I (32674315) into the vacant B (32674330). The comparison funded B directly with both guide doors initially in the same positions. In each case we either retained the B grant or parked it before the two buyers began. One buyer bid at B for an issue to N (32674335). The other bid at D and recorded the destination of its first issue. Each stopped at the first paid job. The receivers signed and parked the purchases, so both questions could be asked on the same copy. We tested each order. Each buyer dates the answer by its own first successful issue.

| Original B preparation | B held | B parked | D’s first customer in either case |
| --- | ---: | ---: | --- |
| Travelling single | 1 grant at B | 2 grants at B | T (32674317) |
| Local refill | 1 grant at B | 2 grants at B | I (32674315) |

D always charged one grant. A second comparison parked B in both arms, admitted one grant at D and let every home spend freely. After the real flight D paid T and stopped. After the local refill D paid I and I paid B. Every issuing home and receiving neighbour signed the corresponding job. The final stock difference is one receipt at T in place of one at B. Only the ready door at D differs. This tests accessibility of the spent guide separately from the resting capture. [Held forecast](PLAN.md) · [Observer pages](books.json.gz)

## One capture and six new grants · 2a

B, I and J (32674325) could spend. All other recipients held their earnings. We matched the three workers’ initial doors using their separately purchased first jobs and filled the single blank vacancy at B equally in all arms. One genuine B capture supplemented with six fresh B grants, one local B refill supplemented with six, and a matched blank with seven fresh grants all gave the same subsequent local pages. B issued nine times and I and J issued three times apiece. After clearance each worker sold its next job through the same door as in its opening survey. Six fresh grants on the blank left no receipt at Z and failed restoration.

| Receiver | N (32674335) | D (32674318) | X (32674404) | Y (32674418) | Z (32674326) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Receipts after seven | 3 | 1 | 1 | 1 | 1 |
| Receipts after six | 3 | 1 | 1 | 1 | 0 |

Both experiments reproduced at widths three and five, with both intake priorities and both service orders. A subsequent work calibration let all five receivers redeem the standing earnings on one copy. In both query orders, withholding those earnings increased the required subsidy by one for every job, including three successive jobs at N. Pooled, X, Y and Z saved **three work grants**. With or without the earnings, the resulting tickets and the local issue and receiver positions agreed. These comparisons use the buyers’ paid local marks. [Held exchange](EXCHANGE_PLAN.md) · [Signed redemption records](redemption.json.gz)

## What an independently electric detector would decide · OW-01 and OW-12

Suppose a portable additive quantity assigns gain $h_u$ to one grant at home $u$. Suppose an issuing worker can also retain a contribution depending on its ready door, and these quantities are conserved through the tested payments. Then a complete turn pays each of the three neighbours and restores the door. Any such account obeys $3h_u=\sum_{v\sim u}h_v$ at every worker that made a complete turn. The observed restored exchange gives, exactly,

$$7h_B=3h_N+h_D+h_X+h_Y+h_Z.$$

In a proposed electric unit where **D and N each independently read +1**, a sharp half at B requires a pooled reading of **−½** across X, Y and Z. A sharp unit at B requires **+3**. Even a lower bound of zero for this one pooled reading would give $h_B\ge4/7$. With independent lower bounds for N, D and the pool, substitute each bound into the same linear equation. Exact work redemption already gives +3 on the *work* scale. The electric identification requires an independently calibrated signed interaction on this preparation or a finite implication forcing its response.

The donor D can also be calibrated through the [thirteen-worker pickup](../outlet_calibration/README.md) and [nine-worker pickup](../outlet_calibration/reciprocal_bonds/extended_pickup/README.md). Use K=32674328, M=32674307, L=32676893, U=32676868, A=32676894 and V=32676882. Their signed full-turn records give $h_T=3h_K-h_N-h_M$, $h_V=3h_L-h_U-h_A$ and $h_D=3h_T-h_V-h_K$. If K, N, M, L, U and A each read one on the portable detector, then D, T and V each read one, with arbitrary signs elsewhere. In the original two-payment flight the retained change at the two guide doors is $(h_D-h_I)+(h_I-h_B)=1-h_B$. After the ungated one-grant challenge, the remaining door difference at D contributes $h_D-h_T=0$. This moves the half-versus-unit question onto a comparison of separately addressable standing receipts.

The [exact checker](read.py) exhibits a signed half-unit account and a unit account satisfying all **21** distinct working-home balance equations of the two archived pickups and the measured guide and exchange. It also exhibits an account attaining $4/7$ with a zero pooled response. This bound applies to the named B preparation under the stated premises. The general sharp-charge claim for independently isolatable products still requires the [electric response and isolatability premises](../../../../../openwave/ChargeSpectrum.lean). The three-receipt pool is a bounded test of the first of these links.

**Can an existing signed detector supply that comparison?** On the [independently calibrated three-valued meter](../../../charge/README.md) the same sites have residues D=2, N=0, B=2 and (X,Y,Z)=(2,0,1). The pool reads zero modulo three, but the proposed equal electric references D and N already read differently. On the [signed optical work meter](../../../photon/charged_target/converted_pair/EXTENDED.md), changing its private outlet gain $a$ at I gives $h_D=a/3$ and $h_N=21-a$. Equal readings would select $a=63/4$ and give both $21/4$ optical units. This choice is incompatible with an [integral reading reducing to the ternary meter](../../../../../openwave/charge/coverage/central/optical_product/LIFT.md). The calibrated detector predicts different residues for two B grants and one D grant since $2q_B-q_D=2$ modulo three. Using that distinction to exclude an electric half on B would require every electrically neutral difference on this menu to have zero ternary residue. [Cold check on both archives](secondary_meter.py)

## Reproduce

Run `python3 -IBS read.py`, `python3 -IBS redeem.py` and `python3 -IBS secondary_meter.py` for the record and rational-arithmetic checks. With the reference environment, `python3 -IB acquire.py` and `python3 -IB redeem.py --native` repeat the native trials and compare the complete archives byte for byte.
