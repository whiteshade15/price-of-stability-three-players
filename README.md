# Price of stability of undirected network design games with three players

Cyrus White (whiteshade15). Found and written with the help of an AI system (Claude); checked by programs, no human referee.

Three players each buy a path between their two terminals in an undirected graph with nonnegative edge costs; every edge cost is split equally among its users.
The price of stability (PoS) is the cost of the cheapest pure Nash equilibrium divided by the optimum; we take the supremum over all games.

| Case | Before | Here |
|---|---|---|
| Common sink (multicast) | [1.524, 1.532], as printed in the abstract of Bilò and Bove 2011 (full paper not read) | **141/92 ≈ 1.53261**: lower bound by an explicit family; matching upper bound proved below, possibly already in the 2011 paper |
| General | ≥ 1451/922 ≈ 1.57375 (LAIF, arXiv:2612.01141, computer-assisted claim; 1769/1126 before that, arXiv:1211.2090); ≤ 286/175 ≈ 1.63429 (Bilò and Bove 2011, as cited in arXiv:1211.2090) | ≥ **413/262 ≈ 1.57634** |

Both values are limits of explicit families; 141/92 is not attained. The general case stays open between 413/262 and 286/175.

**Reservation.** We read only the abstract of the 2011 paper (paywalled). Taken literally, its upper bound 1.532 is below 141/92 = 1.53260...,
so it would contradict our lower bound. We think it is 141/92 truncated: for broadcast games the same abstract prints 1.485, where our numerical
search points to 52/35 = 1.48571..., which would round to 1.486. If so, the upper bound was already known. We do not claim it as new, and we cannot
say whether the exact value is new. Our literature search found no other source for these values, but it was not exhaustive (OpenAlex, arXiv, GitHub, Zenodo and the web, 30 December 2026).

## Check
`python3 verify.py` (standard library, exact fractions, under a second). Expected: three lines. The first contains `limit 413/262`, the second
`limit 141/92`, the third `certificate valid, cost(N) <= 141/92 * OPT`. For each family (edge costs w + eps*d, listed in the script) and every
0 < eps ≤ 1e-4, it checks that the stated optimum is optimal and that all strategy profiles but one have a strictly improving deviation. A pure
equilibrium always exists (Rosenthal potential), so the remaining profile is the only one, and its cost ratio tends to the limit as eps → 0.
The script also checks the certificate used below.

## Upper bound 141/92
Let Phi be the Rosenthal potential: the sum over edges of cost times H(number of users), with H(0)=0, H(1)=1, H(2)=3/2, H(3)=11/6.
Let N minimise Phi; N is an equilibrium. Let O be an inclusion-minimal edge set of minimum cost joining the three sources to the sink: it is a
tree, of cost OPT, and each player has one path in it. Write N_S, O_S for the cost of the edges used in N, respectively O, by exactly the player set S.
In the tree O, the sets S are nested or disjoint, so at most one pair has O_S > 0; rename the players (in N and O together) so that it is {0,1}.

In a modified profile each player i keeps N_i, or follows O to the source of j and then N_j, or follows O to the sink. If the walk is not simple,
take a simple path inside it; no edge gets more users. Going from source i to source j in O uses exactly the edges whose set S contains one of i, j but
not both. For each class, count the walks using it: a_S for N_S and b_S for O_S. An edge in both N and O is counted once in each. Since H(a+b) ≤ H(a)+H(b),
Phi(N) ≤ Phi(modified) ≤ sum of H(a_S) N_S + sum of H(b_S) O_S.
Adding six such inequalities with the weights `LAM` in `verify.py` gives cost(N) ≤ (141/92) OPT; the script checks this class by class.
If OPT = 0 then cost(N) = 0, and we set the ratio to 1.

The bound is not attained. If OPT > 0 and the best equilibrium had cost (141/92) OPT, every inequality with positive weight would be tight, including the one where all
players follow O. Then Phi(O) = Phi(N), so O would be an equilibrium of cost OPT and the ratio would be 1.

## Files
`verify.py`: exact proof checks. `review/`: separate checkers and a report (in French) written by a second AI session on an earlier version; its
requested changes refer to that version. `search/`: heuristic floating-point search, with commands (notes in French) and logs; it found nothing above
413/262 on up to 8 vertices, which is not a proof. Only `verify.py` is needed for the proofs. The other programs need g++, numpy, scipy and highspy.

## References
- V. Bilò, R. Bove, Journal of Interconnection Networks 12 (2011), doi:10.1142/S0219265911002824.
- Y. Disser, A. E. Feldmann, M. Klimm, M. Mihalák, arXiv:1211.2090.
- LAIF, arXiv:2612.01141, section 10.2.2.
