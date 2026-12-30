#!/usr/bin/env python3
"""Independent exact check of the two families (does not import verify.py; only the numeric data is copied).
Method: for each strategy profile, compute exactly the full set of eps > 0 at which it is a Nash equilibrium
(an interval cut out by linear inequalities), and the same for 'the claimed optimum is optimal'."""
from fractions import Fraction as Q
from itertools import product
INST = {
 'multicast': dict(P=[(4,5),(6,5),(3,5)], opt={0,1,2,3,4,5}, ne={3,5,6,7}, lim=Q(141,92), E="""0 1 14/115 22/115
1 3 3/23 10/161
1 4 3/23 10/161
2 5 117/460 9/115
0 6 59/460 421/805
2 6 27/115 -738/805
4 5 12/23 -282/161
3 5 12/23 -282/161
2 3 363/920 -1273/1610
0 4 22/115 -678/805"""),
 'general': dict(P=[(3,1),(0,5),(2,5)], opt={0,1,2,3,4}, ne={0,4,5,6,7}, lim=Q(413,262), E="""0 1 10/131 4/131
1 2 38/131 98/393
2 3 45/131 18/131
3 4 180/917 160/131
4 5 86/917 -644/393
0 3 887/1834 -433/393
0 5 63/131 -132/131
2 4 405/917 -33/131""")}
class NE_interval:
    """{eps>0 : all a+b*eps <= 0}: closed/open handled via (lo, lo_closed, hi)"""
    def __init__(s): s.lo=Q(0); s.lo_open=True; s.hi=None; s.empty=False
    def cut(s,a,b):            # require a + b eps <= 0
        if b==0:
            if a>0: s.empty=True
        elif b>0:
            h=-a/b
            if s.hi is None or h<s.hi: s.hi=h
        else:
            l=-a/b
            if l>s.lo: s.lo=l; s.lo_open=False
        if s.hi is not None and (s.hi<s.lo or (s.hi==s.lo and s.lo_open)): s.empty=True
def run(name,I):
    ed=[l.split() for l in I['E'].splitlines()]
    ed=[(int(u),int(v),Q(w),Q(d)) for u,v,w,d in ed]; m=len(ed)
    nv=1+max(max(e[:2]) for e in ed)
    # simple paths by brute force over ALL edge subsets (no DFS): subset is an s-t path iff degrees are right and connected
    def is_path(mask,s,t):
        deg=[0]*nv
        for k in range(m):
            if mask>>k&1: deg[ed[k][0]]+=1; deg[ed[k][1]]+=1
        if deg[s]!=1 or deg[t]!=1 or any(d not in(0,2) for v,d in enumerate(deg) if v not in(s,t)): return False
        x=s; used=0; cnt=0
        while x!=t:
            for k in range(m):
                if mask>>k&1 and not used>>k&1 and x in ed[k][:2]:
                    used|=1<<k; x=ed[k][0]+ed[k][1]-x; break
            else: return False
        return used==mask
    strat=[[M for M in range(1,1<<m) if is_path(M,s,t)] for s,t in I['P']]
    # adequacy: positive costs range
    pmax=min((-w/d for *_,w,d in ed if d<0))
    assert all(w>0 for *_,w,_ in ed)
    half=[Q(1),Q(1,2),Q(1,3)]
    lin=lambda S,o:tuple(sum((ed[k][c]*half[sum(x>>k&1 for x in o)] for k in range(m) if S>>k&1),Q(0)) for c in(2,3))
    optm=sum(1<<k for k in I['opt']); A=lin(optm,())
    ivs=[]; opthi=None; tot=0
    mincost=[]
    for prof in product(*strat):
        tot+=1
        J=NE_interval()
        for i in range(3):
            o=[prof[j] for j in range(3) if j!=i]; me=lin(prof[i],o)
            for q in strat[i]:
                if q!=prof[i]:
                    b=lin(q,o); J.cut(me[0]-b[0],me[1]-b[1])
        C=lin(prof[0]|prof[1]|prof[2],()); mincost.append(C)
        a,b=C[0]-A[0],C[1]-A[1]
        assert a>=0 and not(a==0 and b<0),('opt',prof)
        if b<0: opthi=-a/b if opthi is None else min(opthi,-a/b)
        if not J.empty: ivs.append((J.lo,J.lo_open,J.hi,prof,C))
    assert any(C==A for C in mincost),'opt not attained'
    ivs.sort(key=lambda z:(z[0],z[3]))
    print(name,'paths',list(map(len,strat)),'profiles',tot,'edge costs >0 for eps <',pmax,float(pmax),'| opt valid for eps <=',opthi, opthi and float(opthi))
    for lo,op,hi,p,C in ivs[:6]:
        print('  NE on eps in',"(" if op else "[",lo,float(lo),',',hi, None if hi is None else float(hi),']','edges',[[k for k in range(m) if x>>k&1] for x in p],'cost',C, 'ratio0',C[0]/A[0])
    first=[z for z in ivs if z[0]==0]
    assert len(first)==1 and {k for k in range(m) if (first[0][3][0]|first[0][3][1]|first[0][3][2])>>k&1}==I['ne']
    nxt=min([z[0] for z in ivs if z[0]>0] or [Q(10**9)]); top=min(x for x in(nxt,first[0][2],pmax,opthi) if x is not None)
    print('  => unique NE and claimed optimum for all 0<eps<',top,float(top)); assert top>Q(1,10**4)
    C=first[0][4]
    for e in(Q(1,10**4),Q(1,10**5),Q(1,10**7)):
        nes=[z for z in ivs if z[0]<=e and(z[2] is None or e<=z[2])]
        assert len(nes)==1
        opt=min(c[0]+e*c[1] for c in mincost); r=(C[0]+e*C[1])/opt
        print('  eps',e,'#NE',len(nes),'PoS',float(r),'limit-PoS',float(I['lim']-r))
    assert C[0]/A[0]==I['lim']
    # eps=0 : is the game with exact limit costs having a cheaper NE?
    best=None
    for prof in product(*strat):
        ok=True
        for i in range(3):
            o=[prof[j] for j in range(3) if j!=i]; me=lin(prof[i],o)[0]
            if any(lin(q,o)[0]<me for q in strat[i]): ok=False;break
        if ok:
            c=lin(prof[0]|prof[1]|prof[2],())[0]/A[0]; best=c if best is None else min(best,c)
    print('  at eps=0 exactly: PoS =',best)
for n,I in INST.items(): run(n,I)
