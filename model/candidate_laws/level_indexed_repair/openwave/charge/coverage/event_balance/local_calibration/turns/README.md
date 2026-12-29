# Turning three workers’ doors at matched holdings · OW-01, OW-12

On the complete Level 0 sphere, **worker 16 can turn its ready door while keeping one resident and leaving exactly one extra unit at each of its three neighbours**. After source 0's release, a fresh funded issue from 16 pays **5, 19, 27, 5** after zero, one, two or three turns. On the source-1 arm it pays **27, 5, 19, 27**. Workers 0 and 10 also display all three settings and return to their original next payee on the third turn. [Acquired tickets and price panels](books.json.gz)

**What was paid (2a and 2b).** On opening 5007, clear fourteen grants at source 1. On separate copies let 0 release one grant, let 1 release one, or omit the release. Both source releases reach outlet 35 and reproduce the original books. At each cut choose one of the three workers. For each desired turn give that worker one grant and let it issue once. Directly fund each neighbour its door has yet to pay. Each setting costs three grants. Through the setup the neighbours keep every incoming unit. The worker returns to holding one after each issue. All 38 workers' disposable spending tests, and the balance of the matched bilateral receipts, confirm identical final holdings across all four settings. [Original source comparison](../../README.md)

The chosen worker prices its three physical doors on copies. A separate funded issue confirms its cheapest door with the payee. After source 0's release, worker 16 starts at credit 108 with 111 issues already recorded. With one paid turn its next issue goes to 19. Neighbour 5 has received the preceding paid transfer at its own credit 114. Directly funding all three neighbours leaves 5 as the next payee. After three paid turns or three direct grants the complete local price test and the fresh probe write identical new compact words. The earlier funding ledgers, payment histories and local dates distinguish the preparations. [Native acquisition](acquire.py) · [Receipt reader](check.py)

## Three measurements that would settle the source difference

For the conserved additive stock-and-door meters with six stable outlet gains, let $h_u$ denote the charge of a grant at $u$. Write $b_u(k)$ for its door contribution at physical ready side $k$. Conservation on each paid contact $u\to v$ gives $\delta_{u\to v}=b_u(k+1)-b_u(k)=h_u-h_v$, with sides cyclic. At the compensated cut only the chosen door changes among workers' stocks and doors. Replacing direct funding at $v$ with a grant at $u$ holds the **amount of work** fixed. Its charge can change by $h_u-h_v$. [Classification and earlier four-worker measurement](../README.md)

The paid path $0,5,16,19,10,1$ gives an exact sum for $d=h_0-h_1$. Let $B_u(k)$ be the local electric reading with one resident and ready side $k$, relative to any common reference at that worker. In physical side order the measured payees are $(3,11,5)$ at 0, $(19,27,5)$ at 16 and $(15,19,1)$ at 10. Telescoping along the path gives

$$
d=[B_0(0)-B_0(2)]
 +[B_{16}(1)+B_{16}(2)-2B_{16}(0)]
 +[B_{10}(0)+B_{10}(1)-2B_{10}(2)].
$$

Thus 0 compares two settings. Each other worker compares the mean of two settings with its remaining setting and gives that contrast weight two. Errors of at most $\epsilon$ on each of these three contrasts give at most $5\epsilon$ on $d$. An invariant electric reading under all three local turns would force $d=0$. No two workers' full three-door invariances suffice for every choice of the six signed gains. The earlier four-worker minimum covers one prescribed contrast at each worker on the original source cuts. [Exact check in all six gain coordinates](check.py)

**Distinguishing prediction.** Uniform outlet gains predict zero charge step everywhere. The conserved comparison with $h_0=1$ and $h_1=1/2$ and alternating gains $15/2,-6$ predicts steps **+½, −½, 0** at worker 16's doors to 19, 27 and 5. It predicts zero at 0 and 10. A sign-calibrated local electric comparison at 16 can therefore separate those two meters. The three workers together cover the full meter class. The experiment establishes the compensated settings and their paid readout. Their electrical response in one electron unit, and transfer to independently isolatable products, remain open. The installed twelve-port rotations conjugate the internal port operators. Their identification with a charge-neutral physical turn of a funded worker's ready door requires this operational bridge. [Installed-response control](../../../../../../PORTS.md)

Run `python3 -IBS check.py` for the records, the telescoping identity and the two-site controls. Run `python -IB acquire.py` in the reference simulator environment to reacquire the experiment.
