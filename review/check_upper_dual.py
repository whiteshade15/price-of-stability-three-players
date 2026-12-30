#!/usr/bin/env python3
"""Independent derivation of the dual certificate for the 3-player multicast bound.
Instead of the closed formulas of the write-up, each class of edges is represented by one concrete edge and the deviation
walks are simulated: O is a rooted tree given by laminar classes; N_i / O_i are the lists of class-edges on player i's path;
'O-path from source i to source j' is the symmetric difference of O_i and O_j."""
from fractions import Fraction as Q
from itertools import product, combinations
import sys
H=lambda n: sum((Q(1,k) for k in range(1,n+1)),Q(0))
CL=[frozenset(c) for r in(1,2,3) for c in combinations(range(3),r)]
NP=[{('N',S) for S in CL if i in S} for i in range(3)]
def rows(shared):
    OC=[S for S in CL if len(S)!=2 or S==shared]
    OP=[{('O',S) for S in OC if i in S} for i in range(3)]
    var=[('N',S) for S in CL]+[('O',S) for S in OC]
    R={}
    for ch in product(range(4),repeat=3):
        nu={v:0 for v in var}; no=dict(nu)
        for i,j in enumerate(ch):
            if j==i: legN,legO=NP[i],set()
            elif j==3: legN,legO=set(),OP[i]
            else: legN,legO=NP[j],OP[i]^OP[j]
            for v in legN: nu[v]+=1
            for v in legO: no[v]+=1
        # worst case per class: N-part and O-part of a same physical edge are charged separately
        R[ch]={v:H(nu[v])+H(no[v]) for v in var}
    return var,R
if __name__=='__main__':
    lam={(0,0,0):Q(33,322),(1,1,1):Q(33,322),(0,0,3):Q(9,46),(1,1,2):Q(9,46),(2,2,2):Q(12,77),(3,3,3):Q(369,506)}
    var,R=rows(frozenset({0,1})); base=R[(0,1,2)]
    B=Q(141,92)
    for v in var:
        c=sum(l*(R[ch][v]-base[v]) for ch,l in lam.items())   # sum lam*(Phi(ch)-Phi(N)) >= 0, coefficient of v
        s=(-1 if v[0]=='N' else B)-c                            # B*OPT - c(N) - sum must have coefficients >= 0
        print(v[0],sorted(v[1]),'slack',s); assert s>=0
    print('certificate OK')
    # subadditivity of H on the relevant range, and monotonicity
    assert all(H(a+b)<=H(a)+H(b) for a in range(4) for b in range(4))
    # LP optimum over all 63 inequalities, for each choice of the shared pair and without it (float, HiGHS)
    from scipy.optimize import linprog
    for sh in [frozenset(p) for p in combinations(range(3),2)]:
        var,R=rows(sh); base=R[(0,1,2)]
        c=[-1 if v[0]=='N' else 0 for v in var]
        A=[[float(base[v]-R[ch][v]) for v in var] for ch in R]
        r=linprog(c,A_ub=A,b_ub=[0]*len(A),A_eq=[[0 if v[0]=='N' else 1 for v in var]],b_eq=[1])
        print('shared',sorted(sh),'LP max c(N)/OPT',-r.fun,'141/92 =',141/92, {(v[0],tuple(sorted(v[1]))):round(x,5) for v,x in zip(var,r.x) if x>1e-9})
