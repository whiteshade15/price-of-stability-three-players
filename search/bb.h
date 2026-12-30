#include <bits/stdc++.h>
using namespace std;
typedef unsigned U; typedef unsigned long long ULL;
const double D=1e-5; const int MM=18, MR=150;
struct Tab{ int m,r; double z; double c[MM]; int nb[MM]; int bs[MR]; double b[MR]; double a[MR][MM];
  void cp(const Tab&o){m=o.m;r=o.r;z=o.z;memcpy(c,o.c,sizeof(double)*m);memcpy(nb,o.nb,sizeof(int)*m);memcpy(bs,o.bs,sizeof(int)*r);memcpy(b,o.b,sizeof(double)*r);memcpy(a,o.a,sizeof(a[0])*r);}
  void piv(int i,int j){ double p=a[i][j],ip=1/p; // b_i = B - sum a nb ; nb_j = (B - b_i - ..)/p
    b[i]*=ip; for(int k=0;k<m;k++)if(k!=j)a[i][k]*=ip; a[i][j]=ip;
    for(int t=0;t<r;t++)if(t!=i){double f=a[t][j];if(f==0)continue; b[t]-=f*b[i]; for(int k=0;k<m;k++)if(k!=j)a[t][k]-=f*a[i][k]; a[t][j]=-f*ip;}
    double f=c[j]; z+=f*b[i]; for(int k=0;k<m;k++)if(k!=j)c[k]-=f*a[i][k]; c[j]=-f*ip; swap(nb[j],bs[i]); }
  bool primal(){ for(int it=0;it<2000;it++){int j=-1; if(it<200){double bst=1e-10;for(int k=0;k<m;k++)if(c[k]>bst)bst=c[k],j=k;} else for(int k=0;k<m;k++)if(c[k]>1e-10&&(j<0||nb[k]<nb[j]))j=k;
      if(j<0)return true; int i=-1;double q=1e99;for(int t=0;t<r;t++)if(a[t][j]>1e-9){double v=max(b[t],0.)/a[t][j];if(v<q-1e-13||(v<q+1e-13&&(i<0||bs[t]<bs[i])))q=v,i=t;}
      if(i<0)return false; piv(i,j);} return false;}
  // returns z or -1 when infeasible/cut
  double dual(double cut){ for(int it=0;it<500;it++){ if(z<=cut)return -1; int i=-1;double w=-1e-10;for(int t=0;t<r;t++)if(b[t]<w)w=b[t],i=t; if(i<0)return z;
      int j=-1;double q=1e99;for(int k=0;k<m;k++)if(a[i][k]<-1e-9){double v=c[k]/a[i][k];if(v<q-1e-13||(v<q+1e-13&&(j<0||nb[k]<nb[j])))q=v,j=k;}
      if(j<0)return -1; piv(i,j);} return z;}
  void add(const double*g,double rhs,int id){ // constraint g.x >= rhs ; s = g.x - rhs
    double B=-rhs; double row[MM]={0}; int pos[MM];
    for(int e=0;e<m;e++)pos[e]=-1;
    for(int k=0;k<m;k++)if(nb[k]<m)row[k]-=g[nb[k]];
    for(int t=0;t<r;t++)if(bs[t]<m){double f=g[bs[t]];if(f!=0){B+=f*b[t];for(int k=0;k<m;k++)row[k]+=f*a[t][k];}}
    memcpy(a[r],row,sizeof(double)*m);b[r]=B;bs[r]=id;r++;}
  void x(double*v)const{for(int e=0;e<m;e++)v[e]=0;for(int t=0;t<r;t++)if(bs[t]<m)v[bs[t]]=max(0.,b[t]);}
};
struct Prob{
  int n,m; vector<pair<int,int>>E; int te[3][2]; vector<U> P[3]; U OM; int N[3]; U NM;
  double cut; long nodes,maxn; bool to; double bx[MM]; bool found; int cnt; vector<Tab> st;
  vector<double> K[3];
  static double inv(int k){static const double t[4]={0,1,.5,1./3};return t[k];}
  void paths(){ vector<vector<pair<int,int>>> ad(n);for(int k=0;k<m;k++)ad[E[k].first].push_back({E[k].second,k}),ad[E[k].second].push_back({E[k].first,k});
    for(int i=0;i<3;i++){P[i].clear();int t=te[i][1];function<void(int,int,U)>go=[&](int x,int vis,U es){if(x==t){P[i].push_back(es);return;}for(auto&q:ad[x])if(!(vis>>q.first&1))go(q.first,vis|1<<q.first,es|1u<<q.second);};go(te[i][0],1<<te[i][0],0);} }
  size_t states(){return P[0].size()*P[1].size()*P[2].size();}
  void row(const int*S,int i,int Q,double*g){U o1=P[(i+1)%3][S[(i+1)%3]],o2=P[(i+2)%3][S[(i+2)%3]],p=P[i][S[i]],q=P[i][Q];for(int e=0;e<m;e++){double w=inv(1+(o1>>e&1)+(o2>>e&1));g[e]=((double)(p>>e&1)-(double)(q>>e&1))*w;}}
  // set up root; returns bound
  double root(Tab&T){T.m=m;T.r=0;T.z=0;for(int e=0;e<m;e++){T.c[e]=NM>>e&1;T.nb[e]=e;}
    double g[MM];for(int e=0;e<m;e++)g[e]=-(double)(OM>>e&1);cnt=m;T.add(g,-1,cnt++);
    for(int e=0;e<m;e++){double h[MM]={0};h[e]=-1;T.add(h,-3,cnt++);}
    for(int i=0;i<3;i++)for(int Q=0;Q<(int)P[i].size();Q++)if(Q!=N[i]){row(N,i,Q,g);for(int e=0;e<m;e++)g[e]=-g[e];T.add(g,0,cnt++);}
    if(!T.primal())return 9;return T.z;}
  void evalbad(const double*x,double v,vector<pair<double,array<int,3>>>&bad){
    int s0=P[0].size(),s1=P[1].size(),s2=P[2].size();
    static thread_local vector<double> G;static thread_local vector<char> ok;size_t T=(size_t)s0*s1*s2;ok.assign(T,1);
    auto sum=[&](U p,const double*w){double s=0;while(p){int e=__builtin_ctz(p);p&=p-1;s+=w[e];}return s;};
    double w[MM];double cs[2048];
    int sz[3]={s0,s1,s2};size_t str[3]={(size_t)s1*s2,(size_t)s2,1};
    for(int i=0;i<3;i++){int j=(i+1)%3,k=(i+2)%3;for(int b=0;b<sz[j];b++)for(int c=0;c<sz[k];c++){U o1=P[j][b],o2=P[k][c];for(int e=0;e<m;e++)w[e]=x[e]*inv(1+(o1>>e&1)+(o2>>e&1));
        double mn=1e9;for(int p=0;p<sz[i];p++){cs[p]=sum(P[i][p],w);mn=min(mn,cs[p]);}
        size_t base=b*str[j]+c*str[k];for(int p=0;p<sz[i];p++)if(cs[p]>mn+D*.5)ok[base+p*str[i]]=0;}}
    size_t id=0;for(int a=0;a<s0;a++)for(int b=0;b<s1;b++)for(int c=0;c<s2;c++,id++)if(ok[id]){double C=sum(P[0][a]|P[1][b]|P[2][c],x);if(C<v-D*.5)bad.push_back({C,{a,b,c}});}
    sort(bad.begin(),bad.end());}
  void rec(int d){ if(to)return; if(++nodes>maxn){to=true;return;} if((int)st.size()<d+3)st.resize(d+40);
    double x[MM];st[d].x(x);double v=st[d].z; vector<pair<double,array<int,3>>>bad;evalbad(x,v,bad);
    if(bad.empty()){found=true;cut=v;memcpy(bx,x,sizeof(bx));return;}
    if(st[d].r>MR-3){to=true;return;}
    struct Ch{double v;array<double,MM>g;};vector<Ch>best;bool have=false;
    for(size_t j=0;j<bad.size()&&j<5;j++){auto&S=bad[j].second;vector<Ch>ch;
      auto tr=[&](const double*g){Tab&W=st[d+1];W.cp(st[d]);W.add(g,D,cnt+d);double vv=W.dual(cut+1e-6);if(vv>cut+1e-6){Ch c;c.v=vv;memcpy(c.g.data(),g,sizeof(double)*m);ch.push_back(c);}};
      double g[MM];U u=P[0][S[0]]|P[1][S[1]]|P[2][S[2]];for(int e=0;e<m;e++)g[e]=(double)(u>>e&1)-(double)(NM>>e&1);tr(g);
      for(int i=0;i<3;i++)for(int Q=0;Q<(int)P[i].size();Q++)if(Q!=S[i]&&!(have&&ch.size()>=best.size())){row(S.data(),i,Q,g);tr(g);}
      if(!have||ch.size()<best.size())best=ch,have=true; if(best.size()<=1)break;}
    sort(best.begin(),best.end(),[](const Ch&a,const Ch&b){return a.v>b.v;});
    for(auto&c:best){ if(c.v<=cut+1e-6)continue; if((int)st.size()<d+3)st.resize(d+40); st[d+1].cp(st[d]);st[d+1].add(c.g.data(),D,cnt+d);if(st[d+1].dual(cut+1e-6)>0)rec(d+1); if(to)return;}
  }
  // N given as masks
  bool solve(U o,U nm[3],double c0,long mx){ OM=o;NM=nm[0]|nm[1]|nm[2];cut=c0;maxn=mx;nodes=0;to=false;found=false;for(int i=0;i<3;i++){N[i]=-1;for(int q=0;q<(int)P[i].size();q++)if(P[i][q]==nm[i])N[i]=q;if(N[i]<0)return false;}
    if(st.size()<40)st.resize(40); double v=root(st[0]); if(st[0].r>MR-45){to=true;return false;} if(v<=cut)return false; rec(0);return found;}
};
