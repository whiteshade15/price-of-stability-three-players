#include "bb.h"
struct Gn{int n;vector<pair<int,int>>t;int s[6];vector<int>q[3];vector<pair<int,int>>x;double v;};
mt19937_64 R;int MC=0;int rn(int k){return R()%k;}
Prob pr;int NX,maxe;size_t SL;long MX;long TO=0,NK=0,ND=0;unordered_set<ULL>seen;long dupl=0;
ULL mix(ULL x){x^=x>>31;x*=0x9E3779B97F4A7C15ULL;x^=x>>29;x*=0xBF58476D1CE4E5B9ULL;x^=x>>32;return x;}
string desc(const Gn&g){char b[200];string r;sprintf(b,"v=%.7f n=%d te %d %d %d %d %d %d E",g.v,g.n,g.s[0],g.s[1],g.s[2],g.s[3],g.s[4],g.s[5]);r=b;for(int e=0;e<pr.m;e++){sprintf(b," %d-%d:%.6f%s%d%d%d",pr.E[e].first,pr.E[e].second,pr.bx[e],pr.OM>>e&1?"o":"_",0,0,0);b[strlen(b)-3]=0;r+=b;for(int i=0;i<3;i++)r+=(pr.P[i][pr.N[i]]>>e&1)?'1':'0';}return r;}
// evaluates, returns value or -1
double eval(Gn&g,double cut){
  int n=g.n;const int*s=g.s;if(n>NX||s[0]==s[1]||s[2]==s[3]||s[4]==s[5])return -1; if(MC&&(s[1]!=s[3]||s[1]!=s[5]))return -1; if(MC==2)for(int x=0;x<n;x++)if(find(s,s+6,x)==s+6)return -1;
  map<pair<int,int>,int>id;vector<pair<int,int>>E;auto ge=[&](int a,int b){if(a>b)swap(a,b);auto it=id.find({a,b});if(it!=id.end())return it->second;int q=E.size();id[{a,b}]=q;E.push_back({a,b});return q;};
  vector<vector<pair<int,int>>>ad(n);for(auto&e:g.t){int k=ge(e.first,e.second);ad[e.first].push_back({e.second,k});ad[e.second].push_back({e.first,k});}
  int nt=E.size();U om=0;for(int i=0;i<3;i++){U r=0;function<bool(int,int,U)>go=[&](int x,int p,U m){if(x==s[2*i+1]){r=m;return true;}for(auto&y:ad[x])if(y.first!=p&&go(y.first,x,m|1u<<y.second))return true;return false;};if(!go(s[2*i],-1,0))return -1;om|=r;}
  U nm[3]={0,0,0};for(int i=0;i<3;i++){vector<int>p={s[2*i]};for(int x:g.q[i])p.push_back(x);p.push_back(s[2*i+1]);set<int>S(p.begin(),p.end());if(S.size()!=p.size())return -1;for(size_t x=0;x+1<p.size();x++)nm[i]|=1u<<ge(p[x],p[x+1]);}
  for(auto&e:g.x)if(e.first!=e.second)ge(e.first,e.second);
  // drop tree edges unused by O and N : keep as extras
  int m=E.size();if(m>maxe||m>16)return -1;
  vector<int>d2(n,0);for(auto&e:E)d2[e.first]++,d2[e.second]++;for(int x=0;x<n;x++)if(d2[x]<3&&find(s,s+6,x)==s+6)return -1;
  vector<ULL>col(n);for(int x=0;x<n;x++){int q=0;for(int i=0;i<3;i++)q+=(s[2*i]==x||s[2*i+1]==x);col[x]=mix(q+77);}
  for(int it=0;it<6;it++){ULL tp[3];for(int i=0;i<3;i++)tp[i]=mix(col[s[2*i]]+col[s[2*i+1]]+(ULL)__builtin_popcount(nm[i])*131);vector<ULL>nc(n);for(int x=0;x<n;x++){ULL h=mix(col[x])*3;for(int i=0;i<3;i++)if(s[2*i]==x||s[2*i+1]==x)h+=mix(tp[i]^5);nc[x]=h;}
    for(int e=0;e<m;e++){ULL l=0;for(int i=0;i<3;i++)if(nm[i]>>e&1)l+=mix(tp[i]^9);l=mix(l+(om>>e&1)*17+1);nc[E[e].first]+=mix(col[E[e].second]+l);nc[E[e].second]+=mix(col[E[e].first]+l);}for(int x=0;x<n;x++)col[x]=mix(nc[x]);}
  ULL H=0;for(auto x:col)H+=mix(x);if(seen.size()>20000000)seen.clear();if(!seen.insert(H).second){dupl++;return -1;}
  pr.n=n;pr.m=m;pr.E=E;for(int i=0;i<6;i++)pr.te[i/2][i%2]=s[i];pr.paths();if(pr.states()>SL)return -1;for(int i=0;i<3;i++)if(pr.P[i].size()>2000)return -1;
  NK++;bool f=pr.solve(om,nm,cut,MX);TO+=pr.to;ND+=pr.nodes;return f?pr.cut:-1;}
void reroute(Gn&g,int i){vector<int>o;for(int x=0;x<g.n;x++)if(x!=g.s[2*i]&&x!=g.s[2*i+1])o.push_back(x);shuffle(o.begin(),o.end(),R);g.q[i].clear();int l=rn(2)?0:1+rn(3);for(int x=0;x<l&&x<(int)o.size();x++)g.q[i].push_back(o[x]);}
Gn rnd(int n){Gn g;g.n=n;while(1){g.t.clear();vector<int>dg(n,0);for(int i=1;i<n;i++){int u=rn(2)?rn(i):i-1;g.t.push_back({u,i});dg[u]++;dg[i]++;}vector<int>s;for(int i=0;i<n;i++)if(dg[i]==1)s.push_back(i);if(s.size()>6)continue;while(s.size()<6)s.push_back(rn(n));shuffle(s.begin(),s.end(),R);if(MC){sort(s.begin(),s.end());s.erase(unique(s.begin(),s.end()),s.end());shuffle(s.begin(),s.end(),R);if(s.size()>4)continue;while(s.size()<4)s.push_back(rn(n));s={s[0],s[3],s[1],s[3],s[2],s[3]};}if(s[0]==s[1]||s[2]==s[3]||s[4]==s[5])continue;for(int i=0;i<6;i++)g.s[i]=s[i];break;}for(int i=0;i<3;i++)reroute(g,i);return g;}
void contract(Gn&g,int k){int a=g.t[k].first,b=g.t[k].second;g.t.erase(g.t.begin()+k);if(a>b)swap(a,b);auto f=[&](int x){if(x==b)x=a;return x>b?x-1:x;};for(auto&e:g.t)e={f(e.first),f(e.second)};for(auto&e:g.x)e={f(e.first),f(e.second)};for(int i=0;i<6;i++)g.s[i]=f(g.s[i]);
  for(int i=0;i<3;i++){vector<int>r;for(int x:g.q[i]){x=f(x);if(x!=g.s[2*i]&&x!=g.s[2*i+1]&&find(r.begin(),r.end(),x)==r.end())r.push_back(x);}g.q[i]=r;}g.n--;}
void mut0(Gn&g){int c=1+rn(3);while(c--){int k=rn(12);int n=g.n;
  if(k==0)reroute(g,rn(3));
  else if(k<=2){int i=rn(3);int x=rn(n);if(x!=g.s[2*i]&&x!=g.s[2*i+1]&&find(g.q[i].begin(),g.q[i].end(),x)==g.q[i].end())g.q[i].insert(g.q[i].begin()+rn(g.q[i].size()+1),x);}
  else if(k==3){int i=rn(3);if(g.q[i].size())g.q[i].erase(g.q[i].begin()+rn(g.q[i].size()));}
  else if(k==4){int j=rn(6);int x=rn(n);auto&q=g.q[j/2];q.erase(remove(q.begin(),q.end(),x),q.end());if(x!=g.s[j^1])g.s[j]=x;}
  else if(k<=6&&n<NX){int e=rn(g.t.size());int a=g.t[e].first,b=g.t[e].second;g.t[e]={a,n};g.t.push_back({n,b});g.n++;
     for(int i=0;i<3;i++){vector<int>p={g.s[2*i]};for(int x:g.q[i])p.push_back(x);p.push_back(g.s[2*i+1]);for(size_t z=0;z+1<p.size();z++)if((p[z]==a&&p[z+1]==b)||(p[z]==b&&p[z+1]==a)){g.q[i].insert(g.q[i].begin()+z,n);break;}}
     int w=rn(3);if(w==0){int i=rn(3);if(find(g.q[i].begin(),g.q[i].end(),n)==g.q[i].end())g.q[i].insert(g.q[i].begin()+rn(g.q[i].size()+1),n);}else if(w==1){int j=rn(6);auto&q=g.q[j/2];q.erase(remove(q.begin(),q.end(),n),q.end());g.s[j]=n;}else g.x.push_back({n,rn(n)});}
  else if(k==7&&n<NX){int j=rn(6);int a=g.s[j];g.t.push_back({a,n});g.n++;if(rn(2)){auto&q=g.q[j/2];q.insert(j%2?q.end():q.begin(),a);}g.s[j]=n;}
  else if(k==8&&n>4)contract(g,rn(g.t.size()));
  else if(k==9){int e=rn(g.t.size());auto r=g.t[e];g.t.erase(g.t.begin()+e);vector<int>co(n,0);function<void(int)>go=[&](int x){co[x]=1;for(auto&y:g.t){if(y.first==x&&!co[y.second])go(y.second);if(y.second==x&&!co[y.first])go(y.first);}};go(r.first);int a,b;do a=rn(n);while(!co[a]);do b=rn(n);while(co[b]);g.t.push_back({a,b});if(rn(2))g.x.push_back(r);}
  else if(k==10)g.x.push_back({rn(n),rn(n)});
  else if(g.x.size())g.x.erase(g.x.begin()+rn(g.x.size()));}}
void mut(Gn&g){int t=g.s[1];mut0(g);if(MC){int j=1;if(g.s[3]!=g.s[1]&&g.s[1]==t)j=3;if(g.s[5]!=t&&g.s[1]==t&&g.s[3]==t)j=5;int w=g.s[j];for(int i=0;i<3;i++){g.s[2*i+1]=w;auto&q=g.q[i];q.erase(remove(q.begin(),q.end(),w),q.end());}}}
int main(int c,char**v){R.seed(atoi(v[1]));NX=atoi(v[2]);double T=atof(v[3]);maxe=atoi(v[4]);MX=atol(v[5]);SL=atol(v[6]);int PS=atoi(v[7]);double CMIN=atof(v[8]);double rs=c>9?atof(v[9]):1e9;MC=c>10?atoi(v[10]):0;
  auto t0=chrono::steady_clock::now();auto el=[&]{return chrono::duration<double>(chrono::steady_clock::now()-t0).count();};
  vector<Gn>pool;double B=0;pr.st.resize(40);double lr=0;map<long,int>fin;
  while(el()<T){ if(el()-lr>rs){lr=el();if(pool.size())fin[lround(pool[0].v*1e6)]++;pool.clear();seen.clear();}
    Gn g;double up=0;if(pool.size()<10||rn(20)==0)g=rnd(4+rn(min(NX,6)-3));else{size_t i=min(rn(pool.size()),rn(pool.size()));g=pool[i];if(rn(2)){up=g.v+2e-6;for(int z=1+rn(4);z>0;z--){if(g.x.size()&&rn(4)==0)g.x.erase(g.x.begin()+rn(g.x.size()));g.x.push_back({rn(g.n),rn(g.n)});}}else mut(g);}
    double cut=(int)pool.size()<PS?CMIN:pool.back().v; double x=eval(g,max(cut,up));if(x<0)continue;g.v=x;
    int same=0;for(auto&p:pool)if(fabs(p.v-x)<3e-6)same++;if(same>=4){ // replace one of same if smaller
      for(auto&p:pool)if(fabs(p.v-x)<3e-6&&(p.n>g.n||rn(3)==0)){double pv=p.v;p=g;p.v=max(pv,x);break;}}
    else{pool.push_back(g);sort(pool.begin(),pool.end(),[](const Gn&a,const Gn&b){return a.v>b.v;});if((int)pool.size()>PS)pool.pop_back();}
    if(x>B+1e-7){B=x;printf("%.0f k=%ld %s\n",el(),NK,desc(g).c_str());fflush(stdout);}}
  printf("end k=%ld dupl=%ld to=%ld nodes=%ld pool:",NK,dupl,TO,ND);for(size_t i=0;i<pool.size();i+=4)printf(" %.5f/%d",pool[i].v,pool[i].n);puts("");for(auto&f:fin)printf(" [%.6f x%d]",f.first/1e6,f.second);puts("");}
