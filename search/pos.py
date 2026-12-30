import numpy as np, itertools, random, sys, time, json
import highspy
D=1e-5
class G:
  def __init__(s,n,terms,edges):
    s.n=n;s.T=terms;s.E=edges;m=len(edges);idx={}
    adj=[[] for _ in range(n)]
    for k,(a,b) in enumerate(edges): adj[a].append((b,k));adj[b].append((a,k))
    s.X=[]
    for (u,v) in terms:
      P=[]
      def go(x,vis,es):
        if x==v: P.append(es);return
        for y,k in adj[x]:
          if y not in vis: go(y,vis|{y},es+[k])
      go(u,{u},[])
      M=np.zeros((len(P),m))
      for i,p in enumerate(P): M[i,p]=1
      s.X.append(M)
    s.sz=[len(x) for x in s.X]
    s.ok=min(s.sz)>0
    if not s.ok: return
    a,b,c=s.X
    s.W=[1/(1+b[:,None]+c[None]),1/(1+a[:,None]+c[None]),1/(1+a[:,None]+b[None])]
    s.U=np.maximum(np.maximum(a[:,None,None],b[None,:,None]),c[None,None]) # union
  def tab(s,c):
    A0=np.einsum('pe,bce->pbc',s.X[0],s.W[0]*c,optimize=True)
    A1=np.einsum('pe,ace->apc',s.X[1],s.W[1]*c,optimize=True)
    A2=np.einsum('pe,abe->abp',s.X[2],s.W[2]*c,optimize=True)
    return s.U@c,[A0,A1,A2]
  def ev(s,c,eps=1e-9):
    C,A=s.tab(c)
    g=np.maximum(np.maximum(A[0]-A[0].min(0,keepdims=True),A[1]-A[1].min(1,keepdims=True)),A[2]-A[2].min(2,keepdims=True))
    ne=g<=eps
    return C.min(),np.where(ne,C,1e9).min(),C,A,g
  def row(s,S,i,Q):
    p,q,r=S
    o=[(q,r),(p,r),(p,q)][i]
    w=s.W[i][o]
    return (s.X[i][S[i]]-s.X[i][Q])*w
def solve(g,c0,rng,sw=0.3,maxr=60,init=None):
  # one monotone LP step from c0
  opt,ne,C,A,gn=g.ev(c0,D/2)
  c0=c0/opt; rho0=ne/opt
  C=C/opt;A=[a/opt for a in A];gn=gn/opt
  O=np.unravel_index(C.argmin(),C.shape)
  m=len(c0)
  # per-player gains
  gi=[A[0]-A[0].min(0,keepdims=True),A[1]-A[1].min(1,keepdims=True),A[2]-A[2].min(2,keepdims=True)]
  h=highspy.Highs();h.setOptionValue('output_flag',False)
  inf=highspy.kHighsInf
  for e in range(m): h.addVar(0,3.0)
  h.addVar(0,3.0);h.changeColCost(m,-1.0)
  ix=np.arange(m+1,dtype=np.int32)
  h.addRow(-inf,1.0,m+1,ix,np.append(g.U[O],0.0))
  done=set()
  def choose(S):
    opts=[];
    if C[S]>=rho0-1e-9: opts.append((C[S]-rho0,-1,0))
    for i in range(3):
      if gi[i][S]>=D*0.9:
        o=[(S[1],S[2]),(S[0],S[2]),(S[0],S[1])][i]
        col=[A[0][:,S[1],S[2]],A[1][S[0],:,S[2]],A[2][S[0],S[1],:]][i]
        for Q in np.nonzero(col<=col[S[i]]-D*0.9)[0]: opts.append((col[S[i]]-col[Q],i,int(Q)))
    if not opts: opts=[(0,-1,0)]
    if rng.random()<sw: return rng.choice(opts)
    return max(opts)
  def add(S):
    done.add(S);_,i,Q=choose(S)
    if i<0: h.addRow(0.0,inf,m+1,ix,np.append(g.U[S],-1.0))
    else: h.addRow(D,inf,m+1,ix,np.append(g.row(S,i,Q),0.0))
  c=c0;rho=0
  for it in range(maxr):
    h.run()
    x=np.array(h.getSolution().col_value)
    if len(x)<m+1 or h.getModelStatus()!=highspy.HighsModelStatus.kOptimal: return None
    c,rho=x[:m],x[m]
    if rho<=rho0+1e-7: return c0,rho0
    CC,AA=g.tab(c)
    gg=np.maximum(np.maximum(AA[0]-AA[0].min(0,keepdims=True),AA[1]-AA[1].min(1,keepdims=True)),AA[2]-AA[2].min(2,keepdims=True))
    bad=np.argwhere((gg<D*0.5)&(CC<rho-1e-7))
    if len(bad)==0: return c,rho
    # potential: add up to 40
    v=(CC[tuple(bad.T)]).argsort()
    k=0
    for j in v:
      S=tuple(int(z) for z in bad[j])
      if S not in done: add(S);k+=1
      if k>=40: break
    if k==0: return c0,rho0
  return c0,rho0
def climb(g,rng,c=None,pat=8,tl=30,sw=0.3):
  m=len(g.E)
  if c is None: c=np.array([rng.random()+0.05 for _ in range(m)])
  best=1.0;bc=c/g.ev(c)[0];st=0;t=time.time()
  while st<pat and time.time()-t<tl:
    r=solve(g,bc if st==0 else bc*np.array([1+rng.gauss(0,1e-7) for _ in range(m)]),rng,sw)
    if r is None: st+=1;continue
    c2,_=r
    o,ne,*_=g.ev(c2,D/4)
    v=ne/o
    if v>best+1e-6: best=v;bc=c2/o;st=0
    else: st+=1
  return best,bc
