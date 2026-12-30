#!/usr/bin/env python3
"""Exact checks (Fractions, standard library only). Run: python3 verify.py
Part 1: two families of 3-player games with a unique equilibrium for every 0 < eps <= eps0.
Part 2: LP-dual certificate of the multicast upper bound 141/92."""
import itertools
def need(c, msg="check failed"):
    if not c: raise SystemExit("FAILED: " + str(msg))
from fractions import Fraction as F
def family(name, pairs, edges, eps0, optset, neset, target):
    # edges: (u,v,w,d), cost w + eps*d
    adj = {}
    for k, (u, v, _, _) in enumerate(edges):
        adj.setdefault(u, []).append((v, k)); adj.setdefault(v, []).append((u, k))
    for u, v, w, d in edges: need(w > 0 and w + eps0*d > 0)
    P = []
    for s, t in pairs:
        out = []
        def go(x, vis, es):
            if x == t: out.append(frozenset(es)); return
            for y, k in adj[x]:
                if y not in vis: go(y, vis | {y}, es + [k])
        go(s, {s}, []); P.append(out)
    lin = lambda items: (sum(edges[e][2]*q for e, q in items), sum(edges[e][3]*q for e, q in items))
    pos = lambda l: l[0] >= 0 and l[0] + eps0*l[1] > 0      # => l(eps) > 0 on (0, eps0]
    nonneg = lambda l: l[0] >= 0 and l[0] + eps0*l[1] >= 0
    A = lin([(e, 1) for e in optset]); survivors = []; n = 0
    for S in itertools.product(*P):
        n += 1
        C = lin([(e, 1) for e in S[0] | S[1] | S[2]])
        need(nonneg((C[0]-A[0], C[1]-A[1])), "optimum")
        unstable = False
        for i in range(3):
            o = [S[j] for j in range(3) if j != i]
            sh = lambda p: lin([(e, F(1, 1 + (e in o[0]) + (e in o[1]))) for e in p])
            me = sh(S[i])
            for q in P[i]:
                if q != S[i]:
                    b = sh(q)
                    if pos((me[0]-b[0], me[1]-b[1])): unstable = True; break
            if unstable: break
        if not unstable: survivors.append((S, C))
    need(len(survivors) == 1 and survivors[0][0][0] | survivors[0][0][1] | survivors[0][0][2] == frozenset(neset), "equilibrium")
    C = survivors[0][1]
    need(C[0]/A[0] == target, "limit")
    r = (C[0]+eps0*C[1])/(A[0]+eps0*A[1])
    print(f"{name}: {n} profiles; unique equilibrium for all 0<eps<={eps0}; OPT={A[0]}+({A[1]})eps, "
          f"NE={C[0]}+({C[1]})eps; PoS at eps0 = {r} = {float(r):.6f}; limit {C[0]/A[0]} = {float(C[0]/A[0]):.6f}")
def f(s): return F(s)
family("general", [(3,1),(0,5),(2,5)],
  [(0,1,f('10/131'),f('4/131')),(1,2,f('38/131'),f('98/393')),(2,3,f('45/131'),f('18/131')),(3,4,f('180/917'),f('160/131')),
   (4,5,f('86/917'),f('-644/393')),(0,3,f('887/1834'),f('-433/393')),(0,5,f('63/131'),f('-132/131')),(2,4,f('405/917'),f('-33/131'))],
  F(1,10**4), [0,1,2,3,4], [0,4,5,6,7], F(413,262))
family("multicast", MC_PAIRS := [(4,5),(6,5),(3,5)],
  [(0,1,f('14/115'),f('22/115')),(1,3,f('3/23'),f('10/161')),(1,4,f('3/23'),f('10/161')),(2,5,f('117/460'),f('9/115')),
   (0,6,f('59/460'),f('421/805')),(2,6,f('27/115'),f('-738/805')),(4,5,f('12/23'),f('-282/161')),(3,5,f('12/23'),f('-282/161')),
   (2,3,f('363/920'),f('-1273/1610')),(0,4,f('22/115'),f('-678/805'))],
  F(1,10**4), [0,1,2,3,4,5], [3,5,6,7], F(141,92))
# Part 2. Classes: N_S / O_S = cost of edges used exactly by S in the potential minimiser N / in the optimal tree O.
H = [F(0), F(1), F(3,2), F(11,6)]
CL = [frozenset(s) for r in (1,2,3) for s in itertools.combinations(range(3), r)]
def phi(ch):  # ch[i]=i: keep N-path; ch[i]=j: O-path to terminal j then N-path of j; ch[i]=3: O-path to the sink
    v = {}
    for S in CL:
        v['N', S] = H[sum(1 for i in range(3) if ch[i] != 3 and ch[i] in S)]
        v['O', S] = H[sum(1 for i in range(3) if ch[i] != i and ((i in S) != (ch[i] in S)))]
    return v
LAM = {(0,0,0):F(33,322),(1,1,1):F(33,322),(0,0,3):F(9,46),(1,1,2):F(9,46),(2,2,2):F(12,77),(3,3,3):F(369,506)}
R = F(141, 92); base = phi((0,1,2))
for t in 'NO':
    for S in CL:
        if t == 'O' and len(S) == 2 and S != frozenset({0,1}): continue   # laminar: WLOG the only shared pair is {0,1}
        lhs = F(int(t == 'N'))
        rhs = sum(l*(base[t,S]-phi(ch)[t,S]) for ch, l in LAM.items()) + (R if t == 'O' else 0)
        need(all(l >= 0 for l in LAM.values()) and lhs <= rhs, (t, S, lhs, rhs))
print("multicast upper bound: certificate valid, cost(N) <= 141/92 * OPT")
