# Can neutral words carry the complement of the charged positions?

**Yes, on a prepared register.** A sequence of six exchanges at the junction of slots 2, 1, 3 and 26 restores the set of occupied charged positions and reverses the order of two neutral labels. The alternating preparation gives minus against a matched identity. The symmetric preparation gives plus on exactly the same routes. The neutral selector supplies the distinction. An exchange of two empty words alone gives plus in both tests.

[Address and routing program](frame_neutral.py) · [Independent replay](test_frame_neutral.py) · [Charged arms](FRAME_ARMS.md)

## The contacts and the blank

Use Level 4 of `20261203-electric-seams-v1`, seed 2026120113. Manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`, journal SHA-256 `bcb6e3a640ca2d4214c754f6d02720a0b0754006203deb0b2831d1982c1e9593`. The journal supplies addresses, enrollment and zero electric readings on the new contacts. Supply fresh stocks on a replica.

Open the stem from connector 3010 to 3011. Starting at 3011 take 160 owners in breadth-first gateway order outside the charged tree. Skip owners with a strict booking or a nonzero reading on any enrolled link. Keep only the parent edges, the stem and the original charged tree. The joined tree has 1,337 owners, 1,336 active links and 853 closed incident links. Park the stem. The extension adds no cycle or charge change.

Group consecutive owners into words of five, low bit first. Use vacancy for zero and the upper single for one. The first 30 words hold values 1 through 30. The two custody words hold zero. This uses 75 uppers and 85 vacancies. Value 31 is unused. Value zero at ordinary slot $i$ marks an active charged arm $i$. The custody owners are (2805, 2806, 4168, 4219, 4197) and (4198, 2990, 2979, 4112, 4193).

To exchange two bits, swap along the unique path, then back over all but the last edge. Only the endpoints exchange. Every native swap has amplitude one, no collar and zero flux change on all four binary inputs. Exchange the five pairs in sequence. Depth at most 17 bounds each path length by 34. Pad every word transposition, including identity, to $5(2\cdot34-1)=335$ matched comparisons on the participating clocks. The charged routing can run concurrently on disjoint sites. When held, the charged frame still pays its own c4 phase.

## Prepare the register once

Supply coherent controls. For $i=29,28,\ldots,1$ prepare a uniform digit $d_i$ from 0 to $i$, and exchange slots $i,d_i$. Apply phase $-1$ for each $d_i\ne i$ in the alternating preparation or $+1$ throughout for the symmetric control. Both use 9,715 routing comparisons. No sign is applied by subsequent slot transfers.

Every terminal order $w$ occurs once. Starting from the ordered blank, locate the requested label $w_i$ among the first $i+1$ words, exchange it into slot $i$ and repeat. This recovers exactly the choice list $d(w)$. Its sign is the parity of $w$ since every nonidentity choice is one transposition.

Use an additional reversible comparison on the orthogonal word basis. Subtract $d_i(w)$ modulo $i+1$ from every digit with the words unchanged. This is a permutation on each control basis for fixed $w$. Extend it by identity outside the distinct-label subspace. The comparison can compute the digits in scratch space, subtract, then reverse the computation. Every occupied branch now has the same zero control, leaving the normalized sum over all label orders with the chosen signs. This deterministic erasure is supplied apparatus. A second option projects the control onto the initial uniform row after the sign pulses. Each distinct word order then has amplitude of magnitude $1/30!$, so the herald probability is $1/30!$. Neither route needs a list of permutations.

Both preparations require that coherent routing leave no readable intermediate word or path record. Merely discarding the choice registers would leave a mixture with identical readings for the two settings. Preparatory comparison and control costs beyond the counted swaps are separate from the native schedule.

## Extract the labels

For $k=1,2$ and ordered slots $H=(h_0,\ldots,h_{k-1})$, swap $h_j$ into custody $30+j$. Each extraction takes $335k$ comparisons. Accept just the ordered custody values $(1,\ldots,k)$, keeping any unused store at zero. At distinct slots the remaining $(30-k)!$ orders give success $1/30$ or $1/870$. Keep every other outcome as a failure. Asking for the same slot twice performs the second full block on a vacancy and fails with certainty in **both** preparations.

On acceptance the stores are in a fixed basis word independent of the selected slots. All other occupied words remain alternating or symmetric. To compute the relative sign, write the requested labels into $H$ in request order and the remaining labels in increasing order into the remaining slots. The sign of this thirty-entry list multiplies the normalized alternating sum in those slots. For increasing $H$ and default custody it is
$\sigma(H)=(-1)^{\sum_j(h_j-j)}$
with zero-based slots. Reversing two requests changes this sign. In the symmetric preparation all signs are positive. Separate custody outcomes or a retained copy of the slot index must not distinguish the histories being recombined.

## Complement phase

Let $P$ move ordinary slot $i$ to $P(i)$, keeping custody fixed. Let $H'$ be the increasing rearrangement of $P(H)$ for increasing $H$. Write $\epsilon_H$ and $\epsilon_C$ for the signs of the induced reorders on the hole list and its complement. Ordering the holes first at each end gives
$\operatorname{sgn}(P)=\sigma(H')\sigma(H)\epsilon_H\epsilon_C$.
The alternating complement itself acquires $\epsilon_C$. Including both canonical extraction signs therefore gives
$\operatorname{sgn}(P)\epsilon_H$.
The full blank has the common factor $\operatorname{sgn}(P)$. A comparison with a hold retains that factor.

For $H=(1,3)$ book (1,2), (2,26), (3,2), (2,1), (26,2), (2,3) on the [enrolled frame contacts](frame_arms.py). The resulting even permutation is $(1\,3)(2\,26)$. The two holes exchange and the two spectator slots exchange. Thus the raw neutral phase against a hold is minus. For $(1\,3)$ alone it is plus. In the joint comparison run a calibrated charged identity in the hold arm for each of the six gates to match the electric phase. The comparison isolates the response of the prepared complement and does not establish intrinsic statistics for a free lower.

## Replay

`blank()` returns the additional stocks and fluxes. `layout()` returns the register addresses and internal tree. `closed()` lists the combined shutters. `extract(H)` and `transfer(P)` return `steps` and `swaps`, with `None` for a hold. `branch(H, labels=None, alternating=True)` gives the exact success probability, canonical sign, sorted remaining slots and labels, and custody. A zero sign denotes the rejected branch. The tests replay all 1,024 ordered word exchanges, all single and double extraction addresses and the six prefixes of the junction comparison.

~~~sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python -B -m "$pkg.frame_neutral"
python -B -m unittest "$pkg.test_frame_neutral"
~~~
