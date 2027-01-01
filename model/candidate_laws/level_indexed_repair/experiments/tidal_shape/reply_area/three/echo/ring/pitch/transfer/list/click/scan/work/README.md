# A job price at 19 distinguishes opposite readings at 8

**2a and 2b · Seven workers, bounded Level 202, opening 1486.** A purchase at 19 predicts both [dial readings at 8](../README.md) in 160 arms. An earlier payment makes one more job affordable on half the dial. That advantage lasts one intake. Across the archived releases, 19 also recovers the hidden grant totals in all 1,960 gaps.

[Replay the two prices](https://ldc.floatingpragma.ai/?view=openwave&experiment=opposite-prices)

[Purchases and signed books](jobs.json.gz) · [Acquisition](acquire.py) · [Reader and finite proof](read.py)

## Which reading can the sponsor predict?

Observer 19 marks a turn by its own three issues and records one if 8 replies before the next turn. Use the [original scan](../README.md#how-8-reads-the-dial). In the last 20 turns of the scan look for two consecutive misses. If none occur, set $x=0$. If their first position is $j$ (numbered from one), take $x=j/2$ for even $j$ and $x=10+(j-1)/2$ for odd $j$. The reader uses an equivalent table on the last 19 bits. At these cuts $x=(D+1)\bmod20$, where $D$ is 8's dial. Once a scan has finished, even the complete 80 reply bits in a repeat scan coincide for $D$ and $D+20$. This restriction concerns that particular measurement.

Now wait $w=-9(x-1)\bmod20$ further turns with no grant to 23. Each turn advances the dial by 29 places, so the two possible positions are now 0 and 20. On matched copies give 23 three units over four turns. Compare granting on turns 1, 2, 3 with granting on turns 2, 3, 4.

Measure the fresh cost of a fixed job at 19 just after the fourth turn. Call the second price minus the first $b$. The early grants save either zero or one. Predict the previous and next dial readings at 8 as

$$
D=(20b-29w)\bmod40,\qquad D_{\rm next}=(20b-1)\bmod40.
$$

The second formula includes $4\cdot29+3=119$ places. Neither the initial number of warm-up turns nor 8's receipts enter the decoder.

| Warm-up | $x$ | Wait | First price | Second price | Previous dial | Next dial |
|---:|---:|---:|---:|---:|---:|---:|
| 64 | 14 | 3 | 383 | 384 | 13 | 19 |
| 84 | 14 | 3 | 435 | 435 | 33 | 39 |

With $h=64$ through 103 warm-up marks take the original first scan and deposit $J=3(h+240)+3$ at 19 as before. Ask 19 for $J$ further payments while holding all other sites on a disposable copy. At the first refusal supply exactly the remaining shortfall. A unit saved pays one job. The two branches of each pair have the same purchase target and the same funding. The receiver and sponsor use their own receipts and turns. Their correspondence and the grant schedule are part of this funded preparation.

The uninterrupted releases finish another scan. Repeating the purchase then **always gives equal prices** in the two arms. In fact the sponsor's advantage on turn four disappears on turn five. All 40 starts gave both predicted dial readings under both receipt priorities. Reverse service traversal preserves every new book. The 40 ordinary starts match the seven corresponding archived prefixes. We designed the instrument after examining the earlier scans and tested it on fresh continuations.

## A balance test with unknown inputs

Consider a gap of $n$ turns between scans. Count all returns $R$ to 19 over that gap **and the following 80-turn scan**. If the scan residues are $x,x'$, the number of grants to 23 in the gap alone is

$$
m=20(R-38)-9n+x'-x.
$$

Thus at a fixed starting residue, over an 80-turn gap an extra 20 grants give one more job at 19 and displace 8 by half a turn. An extra 40 give two more jobs and restore the dial. The reader recovers every total before comparing with the earlier program, including the 1,280 gaps using fair lists. It does not determine the order of those grants.

To derive this balance, assign weights $(18,7,3,2,3,7)$ to $(8,21,38,23,10,3)$ and zero to 19 and collection. Add the weights of pending units to the sum of payer weight minus payee weight on the doors already passed in each current turn, using the normalized door order. Completing a turn subtracts zero except at 8, where the sum is 40. At 8 the closing door pays 19. Each sponsor turn adds 18, a grant at 23 adds 2, and a return subtracts 40. The [finite count](read.py) checks all 91 possibilities after at least 64 turns of this opening. A scan ends at one of 40 positions with this balance equal to $6+2x$. Therefore $2(x'-x)=18(n+80)+2(m+40)-40R$. The balance is a proof device. The actual measurements at 19 use only returns or purchases.

This prices the temporary availability of work. Neither a stored physical energy of the dial nor an independent conversion from energy to frequency follows. Run `python3 -IBS read.py` to check the proofs and books or `python3 -IB acquire.py` with native dependencies to regenerate the new trials.
