# Can two joint signs measure the form?

[Fold](../README.md) · [Plan](PAIR_PLAN.md) · [Service](pairs.py) · [Counts](pairs.json) · [Checks](test_pairs.py)

**2a · Observer measurements.** Two comparisons read the bilinear form of the [response cone](CONE.md) directly. Even allowing for simultaneous sampling error, these readings require at least four real coordinates in any factorization linear in each preparation. **2b · Shared events.** All homes receive the same reports. There is no assignment here of these four coordinates to event separations. The final law remains open.

## Why these two signs suffice

The desk at (6,0) asks XX and then ZZ. Keep the event that both signs are negative. The two parities commute in the [comparison calculation](../QUANTUM.md). Their product is minus YY. Thus four times the probability of the event on independent responses $(t,r)$ and $(v,s)$ is
$$
B((t,r),(v,s))=tv-r_Xs_X-r_Ys_Y-r_Zs_Z.
$$
For selected inputs this includes the probability of passing both selections. Correlation between preparations would invalidate the factorization. The question settings and the two answers use no coordinates of the unknown responses.

The first two signs $a,b$ prepare independent poles on axes $i,j$ from perpendicular inputs. Each pair of signs has probability $1/4$. The joint probability of this pair and the event is $(1-ab\,\delta_{ij})/16$. Summing over signs makes the mean of four times the indicator one. Weighting it by $a$ or $b$ gives zero. Weighting by $ab$ gives $-\delta_{ij}$. This yields the predicted diagonal table in the order scalar, X, Y, Z. The [checks](test_pairs.py) sum every registered branch independently of this derivation.

## What the homes received

There were 8,192 releases per ordered setting per sphere. The sixteen cells in each row of the receipt give the four consecutive signs in lexicographic order, minus first. Here are the raw contrasts, with one common divisor of 2,048. The first four rows use 20 homes and the next four use 80.

~~~text
 2069     1   -33     3
   -1 -2069   -45   -91
   62    48 -2073   -10
   57    51    31 -2042

 2081   -91     3    31
   91 -2081    87   -57
   21     1 -2046   -24
   10    94   -20 -2081
~~~

Each signed summand lies between −4 and 4. Under independent ideal trials the registered simultaneous radius is 0.185026 rounded up. Entries can share trials. A union bound on all 32 entries suffices. All intervals contain the predicted values.

For each row subtract the absolute off-diagonal entries and four radii from its diagonal in the predicted sign. The minimum remainder is 0.1891 and 0.1613 respectively. Every compatible matrix is nonsingular. In a hypothetical null vector the coordinate of largest magnitude would violate its row equation. Hence even the original, unsymmetrized contrasts exclude rank three. Any bilinear representation factors the table through its input spaces, so this also bounds their dimensions below.

Averaging with the transpose preserves the entrywise error bound and gives remainders 0.2274 and 0.2208. Shrinking all off-diagonal entries continuously to zero preserves strict dominance and symmetry throughout. No eigenvalue can cross zero, so the symmetric part has one positive and three negative eigenvalues.

Each digest covers consecutive groups of 256 release digests in setting and seed order. The first release of each group also runs in reverse service order and must match byte for byte. These are native Fold releases with a supplied desk and script. The inference concerns those settings. A higher-dimensional account can reproduce the same table.

~~~sh
python -m model.candidate_laws.fold.transfer.pairs --workers 4
python -m pytest -q model/candidate_laws/fold/transfer/test_pairs.py
~~~
