# Preparing a charged transfer on alternating fixed returns

On fresh Level 4 replicas the owners along a 66-site path can compare the charge crossing each enrolled cut. The [electric readings](alternating_source.py) predict **alternating work of $-1/12$ and $+1/12$** for successive rightward transfers. The return charges set the pattern. It is a property of the prepared medium.

## Which records are original?

The [release reader](fork.py) checks the journal of `20261203-electric-seams-v1/level4`, seed 2026120113. Its SHA-256 is `bcb6e3a640ca2d4214c754f6d02720a0b0754006203deb0b2831d1982c1e9593`. The run manifest SHA-256 is `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Both ends of each entrance record strict service, one output load apiece and zero change on the common seam. The recorded charges in thirds of $e$ identify the two assignments below. Write $U,L$ for the neutral upper and charged lower of the weak pair.

| Owners in path order | Input loads | Recorded output charges | Assignment |
| --- | --- | --- | --- |
| 2661, 2663 | 0, 2 | 0, $-3$ | $U,L$ |
| 10, 11 | 2, 0 | $-3$, 0 | $L,U$ |

Use the same entrance and its vacancy and double on each new replica. Supply $U$ everywhere else on the mobile path. Supply the branch labels, shutters, field and coherent comparisons below. These detector predictions require new preparations. The archived sharp assignments cannot retain the launch coherence.

## The long path

Read the following addresses in order, starting at index zero.

~~~text
2661 2663 2660 3736 3760 3763 3762 3717 3725 3722 3723 3721
4870 4871 4869 4877 4874 4921 4923 4922 4901 4909 4911 4908
4897 4899 4896 5088 5008 5011 5010 5022 5017 5019 5016 5040
4996 1288 1291 1290 1337 1342 1330 1331 1329 1306 1307 1305
1310 1298  417  419  418  465  467  466  337  348  351  349
 346  369  371  370  325  333
~~~

Each mobile owner has one fixed branch. The [address lists and shutter report](alternating_source.py) specify every retained and closed contact. Retain the electric field on the tree of path and branch contacts. Pin branch material and close every additional chord and exit for both material and field. The full tree has 197 owners and 196 links. It closes 30 enrolled chords and 111 exits. No active face remains.

Use one colour at the first site’s branch and at each odd interior index. At even interior indices fill the branch outwards with $L$ then two colours. The last branch holds two colours. Cycle through colour labels 1, 2, 3 in branch order, reading each branch outwards. The 99 colours each carry $+1$ third and the 32 pinned lowers each carry $-3$. Together they return exactly three thirds against the one mobile lower.

`source(n)` retains the first $n$ mobile sites for $2\le n\le66$. For a shorter even path use the next two unused path positions as the two-colour terminal branch. For odd $n$ keep just the first owner of the last branch and put one colour there. Recompute the closures for each aperture.

### What the owners can compare

Let $q_i$ be the signed total on branch $i$. On sharp copies prepare the outward field of each tree link as minus the charge downstream. The other end reads the opposite number. This uniquely solves Gauss's law by eliminating leaves. The path alone encloses $-3$, the entire tree zero. With $L$ at index $k$, the path reading from site $j-1$ to $j$ is

$$
E_j(k)=F_j-3\mathbf1_{k<j},\qquad F_j=\sum_{i<j}q_i=1,2,1,2,\ldots
$$

A rightward [native exchange](../../../electric.py) adds three on the crossed seam. The change in its square is $F_j^2-(F_j-3)^2=6F_j-9$. The other seams keep their readings. Count each link once and let $C_k$ be the total of the squared readings. One-colour, lower plus two-colour and two-colour branches contribute 1, 6 and 5 respectively. Including the path gives

$$
S=C_{n-1}=\sum_{\rm branches} E^2+\sum_{j=1}^{n-1}F_j^2
=\begin{cases}6n-5& n\ {\rm even},\\6n-10& n\ {\rm odd}.\end{cases}
\qquad
\frac{C_k}{36}=\frac{2S+3(-1)^n}{72}+\frac{(-1)^k}{24}.
$$

At $n=66$ the sums alternate between 394 and 391. The full electric midpoint is $785/72$. The work above is the electric contribution with the transfer imposed. At a receiving site $L$ replaces $U$. The load change is zero and $\Delta Q/e=-1$. In a common weak frame $\Delta T_3=-1$ and $\Delta Y=0$. A [vacancy comparison](MEDIUM_SOURCE.md) distinguishes this transfer from adding a single lower. Neither a spin assignment nor a lepton family follows from the work pattern.

## An independent path with compensated ends

Owners 10, 11, 9, 262, 263, 261, 269, 266 and 313 use a separate tree. Close six chords and 15 exits. At each end use a lower followed by one colour. At the two adjacent sites use four colours each. The interior rule continues unchanged. The branch totals and path prefixes are

$$
q=(-2,4,-1,1,-1,1,-1,4,-2),\qquad F=(-2,2,1,2,1,2,1,5).
$$

The complete $C_k$ sequence is $(134,113,116,113,116,113,116,113,134)$. Each endpoint has $18/36=1/2$ extra electric energy above the continued alternation. This offsets the missing diagonal $J/2$ of one exchange at each end for $J=1$. The compensation depends on that gain.

## Coherence and clock controls

In either entrance orientation the [strict column](../../../electric.py) returns two collars of probability $1/2$ each. Within either collar both launch positions remain coherent. Keep the matching fields as part of each alternative. One c4 step with $h=1/3$ and $\kappa=18$ after service gives the normalized amplitudes

$$
(a,b)=\frac{1}{\sqrt{2}}\left(-e^{-i C_0/108},e^{-i C_1/108}\right)
$$

for $L$ at the first or second site. Keep both collars. No herald fails on the ideal column. The verifier rejects unregistered links, reused owners, incompatible charges and incomplete or incorrectly signed writes.

On separate copies hold material for $r$ additional field steps. Compare a controlled full exchange of the first pair against a hold and read the control in the sign basis. Both alternatives have the same last field step at each matched output. The probability of minus is $[1+\cos((r+1)(C_0-C_1)/108)]/2$. Recording the launch position first gives $1/2$ at either delay. The two delays below measure independent quadratures. For 4,096 independent trials per setting on one path, Hoeffding's inequality bounds both frequency errors by 0.028 with probability above 99%.

For a separate clock control, the two entrance owners isolate a neutral upper and vacancy on a replica. The transfer probability $\sin^2(1/6)=0.02752153$ on the first rising branch dates the commissioned exposure as $1/3$ in neutral exchange units. The link between that exposure and each held field step is a setting of the apparatus. On a sharp charged copy with the lower first, activate only that exchange and the full electric energy together for the same exposure. With $\Delta=(C_0-C_1)/36$ the transfer probability is $J^2\sin^2(\sqrt{J^2+\Delta^2}/6)/(J^2+\Delta^2)$. The half-gain control changes the charged exchange while retaining the neutral calibration.

| Entrance | Minus at $r=0$ | Minus at $r=56$ | Transfer at $J=1$ | Transfer at $J=1/2$ |
| --- | ---: | ---: | ---: | ---: |
| 2661, 2663 | 0.99980711 | 0.49373166 | 0.02751975 | 0.00692794 |
| 10, 11 | 0.99057758 | 0.54382322 | 0.02743476 | 0.00690657 |

The [tests](test_alternating_source.py) independently solve the incidence equations, replay the seam writes with the electric reader and check both controls by matrix evolution. The program prints the routes, shutter lists, field sums and probabilities.

~~~sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.alternating_source
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_alternating_source.py
~~~
