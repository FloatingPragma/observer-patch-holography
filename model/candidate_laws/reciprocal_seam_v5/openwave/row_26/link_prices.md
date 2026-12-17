# An exposure signal at fixed mean price on every link

**2a · What the homes compare.** Use the [eight World homes](../../research/holography/common/settled/scatter/README.md#which-records-are-compared)
on fork 204, v5 job `20261216-v5-r13952-02`, shot 0, manifest SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
The opening comes from the archive. These are predictions for supplied
follow-ups. The [odd sign reader](ROUTE_PRICE.md) records a price on
fresh copies stopped before each contact. A different copy finishes both
exposures. Can its terminal odd rate be predicted from the seven mean
prices, even with separate calibrations for centre and plus?

## Two programs per route

Start from the two [54-visit words](../../research/holography/common/settled/scatter/RADII.md).
Each number below inserts four consecutive turns on that edge **after**
that many original visits. Zero means before the first. Read coincident
entries in column order, including repeats. These placements were chosen
by comparing the [exact loop prices](route_coherence.md).

| Program | DB | BA | AC | CX | XZ | CU | UT |
|---|---|---|---|---|---|---|---|
| Centre low | 35,35 | 48,48 | 46 | 45,45 | 49,47 | 47 | 21,0 |
| Centre high | 8,26 | 18,25 | 32 | 29,29 | 49,46 | 47 | 39,0 |
| Plus low | 47,47 | 33,33 | 46 | 48,6 | 34,32 | 32 | 0,0 |
| Plus high | 30,12 | 21,33 | 12 | 6,6 | 34,0 | 32 | 6,16 |

Each program has transport counts $(13,21,14,17,14,9,14)$, then the
DB and AC exposure together, then XZ and UT together. Four turns restore
the entire signal up to a common phase. For each of the 106 contacts the
[test](test_link_prices.py) checks twice the stopped odd probability against
the exchange increment in units $k=\pi/4$, including both simultaneous
questions on independent copies. The electric term $2/108$ per appointment
is constant across all 104 appointments and programs. Preparation, retries,
analysis and recovery lie outside the price window.

## Why all seven prices cancel

Select low or high with a fresh fair bit per offer. At active fraction $p$
choose the DB and AC differences with probability $p/2$ each, otherwise
the XZ sum. For a fixed program the mean inclusive price vector is affine
in $p$. Its slope on low is $k v/4$ and on high **twice** that, with

$$
 v_{\rm centre}=(21,22,10,-12,3,0,5),\qquad
 v_{\rm plus}=(9,16,11,-8,4,0,7).
$$

These are contrasts against the blank. Use $t=\pm1/16$ and set
$p_L=1/2+4t,\ p_H=1/2-2t$. The probabilities are dyadic, so fair local
turns suffice. Choose the program and label before encoding, retaining
them through retries. The inclusive shift is exactly
$k(4t-2\cdot2t)v/8=0$ on each route. Meanwhile the exposure shift is
$kt(1,0,1,0,1,0,1)/2$. Delivery cancels it link by link.
As a control give **both** programs $p=1/2+t$. This preserves both
marginals and the exposure while moving the inclusive vector by $3ktv/8$.

There is an exact detector consequence. Select a link and a uniform
occurrence on that link, counting both exposures in the visit list.
Keep only odd versus all other answers including misses. Its odd rate
is $C_e/(2k n_e)$ for mean inclusive exchange price $C_e$ and
occurrence count $n_e$. This bit has identical laws
at both signs of $t$, also on arbitrarily many independent copies with
fresh choices. Recording the occurrence or the program can break the
equivalence.

## A held contrast and its limits

Choose one of DB, AC, XZ, UT uniformly **after** the exposures and
count every offer. The pulled odd effect is $\operatorname{diag}(1,1,0)/4$
on the three inputs. The rates are $7/64$ and $9/64$, a separation of $1/32$.
Any one prediction based solely on the two vectors of mean inclusive
prices must miss one rate by at least **1/64**. This holds even for
nonlinear functions at the calibrated settings. It does not bound their
sensitivity to imperfect gates.

**2b · Matched observers.** Give the two routes equal weight. Use the
same $t$ for loading and opposite signs for transfer. Hiding low/high
while retaining route and terminal label gives exactly the original
[three-aperture offer law](ENCLOSING.md), including its count law for
independent draws within each route. Thus any unchanged downstream
reader using only these offers and independent settings retains its
predictions. This is a consequence of composition, without new sample
counts. The argument leaves open responses to the history, private
correlations, higher moments or apparatus work. A geometric test needs
an independently calibrated response on these preparations. Neither the
role of the two exposures as a physical source nor a proper duration
follows from the sign comparison.

~~~sh
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs model.candidate_laws.reciprocal_seam_v5.openwave.row_26.test_link_prices
~~~
