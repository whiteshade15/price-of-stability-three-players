import bb,pos,sys,re,json
from fractions import Fraction as F
import numpy as np
from exact import analyse
def lim(line,cut0,DEN=5000):
  te=list(map(int,re.search(r'te ((?:\d+ ){6})',line).group(1).split()));te=[(te[0],te[1]),(te[2],te[3]),(te[4],te[5])]
  E=[];o=[];nn=[[],[],[]]
  for k,m in enumerate(re.finditer(r'(\d+)-(\d+):[\d.]+(o|_)([01])([01])([01])',line)):
    E.append((int(m[1]),int(m[2])));o.append(float(m[3]=='o'))
    for i in range(3):
      if m[4+i]=='1': nn[i].append(k)
  n=max(max(e) for e in E)+1;g=pos.G(n,te,E);tv=np.array(o);Nn=[];On=[]
  for i in range(3):
    v=np.zeros(len(E));v[nn[i]]=1;Nn.append(int(np.where((g.X[i]==v).all(1))[0][0]));On.append(int(np.where((g.X[i]<=tv).all(1))[0][0]))
  sol={}
  for D in (1e-5,2e-5):
    bb.D=D;b=bb.BB(g,tuple(On),tuple(Nn),cut0,20000);b.solve();sol[D]=b.best;print(D,b.cut,b.nodes)
  d=(sol[2e-5]-sol[1e-5])/1e-5;w=sol[1e-5]-d*1e-5
  fw=[F(float(x)).limit_denominator(DEN) for x in w];fd=[F(float(x)).limit_denominator(DEN) for x in d]
  U=set().union(*nn);O=[i for i in range(len(E)) if o[i]]
  print('w',dict(zip(E,map(str,fw))),'\nd',dict(zip(E,map(str,fd))),'resid',max(abs(float(x)-float(f)) for x,f in zip(w,fw)))
  print('OPT',sum(fw[i] for i in O),'N',sum(fw[i] for i in U),float(sum(fw[i] for i in U)))
  for ep in (F(1,10**4),F(1,10**6)):
    r=analyse([[a,b_,x+ep*y] for (a,b_),x,y in zip(E,fw,fd)],te);print(ep,r[0],r[1],len(r[2]),r[2][0],float(r[2][0][0]/r[1]))
  return te,E,fw,fd
if __name__=='__main__':
  line=[l for l in open(sys.argv[1]) if 'v=' in l][-1];lim(line,float(sys.argv[2]))
