# exact check: python3 exact.py < instance (json {edges:[[u,v,cost]],pairs:[[s,t]]})
import sys,json
from fractions import Fraction as F
def analyse(edges,pairs):
  adj={}
  for k,(u,v,_) in enumerate(edges): adj.setdefault(u,[]).append((v,k));adj.setdefault(v,[]).append((u,k))
  c=[F(e[2]) for e in edges]
  P=[]
  for s,t in pairs:
    out=[]
    def go(x,vis,es):
      if x==t: out.append(frozenset(es));return
      for y,k in adj[x]:
        if y not in vis: go(y,vis|{y},es+[k])
    go(s,{s},[]);P.append(out)
  opt=None;ne=[];n=0
  for a in P[0]:
    for b in P[1]:
      for d in P[2]:
        n+=1;S=[a,b,d];C=sum(c[e] for e in a|b|d);opt=C if opt is None else min(opt,C)
        ok=True
        for i in range(3):
          o=[S[j] for j in range(3) if j!=i];sh=lambda p:sum(c[e]/(1+(e in o[0])+(e in o[1])) for e in p)
          me=sh(S[i])
          if any(sh(q)<me for q in P[i]): ok=False;break
        if ok: ne.append((C,[sorted(x) for x in S]))
  ne.sort(key=lambda t:t[0]);return n,opt,ne
if __name__=='__main__':
  d=json.load(sys.stdin);n,o,ne=analyse(d['edges'],d['pairs']);print('profiles',n,'opt',o,'equilibria',len(ne),'best',ne[0],'PoS',ne[0][0]/o,float(ne[0][0]/o))
