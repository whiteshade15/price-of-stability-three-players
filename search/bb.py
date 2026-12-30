from pos import *
class BB:
  def __init__(s,g,O,N,cut,maxn=3000):
    s.g=g;s.O=O;s.N=N;s.cut=cut;s.maxn=maxn;s.m=m=len(g.E);s.nodes=0;s.lps=0;s.best=None
    h=s.h=highspy.Highs();h.setOptionValue('output_flag',False);h.setOptionValue('presolve','off')
    s.ix=np.arange(m,dtype=np.int32);s.inf=highspy.kHighsInf
    for e in range(m): h.addVar(0,2.0)
    s.uN=g.U[N]
    for e in range(m): h.changeColCost(e,-float(s.uN[e]))
    h.addRow(-s.inf,1.0,m,s.ix,g.U[O])
    for i in range(3):
      for Q in range(g.sz[i]):
        if Q!=N[i]: h.addRow(-s.inf,0.0,m,s.ix,g.row(N,i,Q))
    s.nr=1+sum(z-1 for z in g.sz)
  def lp(s):
    s.lps+=1;s.h.run()
    if s.h.getModelStatus()!=highspy.HighsModelStatus.kOptimal: return -1,None
    x=np.array(s.h.getSolution().col_value);return float(s.uN@x),x
  def push(s,r): s.h.addRow(D,s.inf,s.m,s.ix,r);s.nr+=1
  def pop(s): s.nr-=1;s.h.deleteRows(1,np.array([s.nr],dtype=np.int32))
  def opts(s,S):
    o=[s.g.U[S]-s.uN+0.0]  # cost option (>=D)
    for i in range(3):
      for Q in range(s.g.sz[i]):
        if Q!=S[i]:
          r=s.g.row(S,i,Q)
          if r.max()>0: o.append(r)
    return o
  def solve(s):
    v,x=s.lp();s.root=v
    if v<=s.cut: return
    s.rec(v,x)
  def rec(s,v,x):
    s.nodes+=1
    if s.nodes>s.maxn: raise TimeoutError
    C,A=s.g.tab(x)
    gg=np.maximum(np.maximum(A[0]-A[0].min(0,keepdims=True),A[1]-A[1].min(1,keepdims=True)),A[2]-A[2].min(2,keepdims=True))
    bad=np.argwhere((gg<D*.5)&(C<v-D*.5))
    if len(bad)==0:
      s.best=x;s.cut=v;return
    # choose among several by strong branching
    js=C[tuple(bad.T)].argsort()[:4]
    bc=None
    for j in js:
      S=tuple(int(z) for z in bad[j]);ch=[]
      for r in s.opts(S):
        s.push(r);vv,xx=s.lp();s.pop()
        if vv>s.cut+1e-6: ch.append((vv,xx,r))
        if bc is not None and len(ch)>=len(bc) : break
      if bc is None or len(ch)<len(bc): bc=ch
      if len(bc)<=1: break
    bc.sort(key=lambda t:-t[0])
    for vv,xx,r in bc:
      if vv<=s.cut+1e-6: continue
      s.push(r);s.lps+=0;s.rec(vv,xx);s.pop()
