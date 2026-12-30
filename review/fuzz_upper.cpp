// Adversarial numeric test of c(N) <= 141/92 OPT, exact integers. N = WORST (most expensive) potential minimiser.
// Also checks every step of the proof: O is a tree, classes laminar, Phi(N) <= Phi(ch) <= class bound for the 64 deviations.
// usage: fuzz seed seconds mode(0 random,1 hill-climb on c(N)/OPT,2 hill-climb on best-NE/OPT, 3 = as 1 but every start is the paper's multicast instance at eps=1e-4 rounded)
#include <bits/stdc++.h>
using namespace std; typedef long long ll; typedef unsigned U;
mt19937_64 rng; int rnd(int a,int b){return a+(int)(rng()%(U)(b-a+1));}
const ll H6[8]={0,6,9,11,12,13,14,15}; // floor beyond 3 not used in checks (kept for bounds a+b handled separately)
struct G{int n,m;int u[14],v[14];ll w[14];int s[3];int t;};
void paths(const G&g,int x,int t,U vis,U es,vector<U>&o){ if(x==t){o.push_back(es);return;} for(int k=0;k<g.m;k++){int y; if(g.u[k]==x)y=g.v[k]; else if(g.v[k]==x)y=g.u[k]; else continue; if(vis>>y&1)continue; paths(g,y,t,vis|1u<<y,es|1u<<k,o);} }
struct R{bool ok;ll cN,opt,ne;U N[3];U O;};
ll cost(const G&g,U M){ll c=0;for(int k=0;k<g.m;k++)if(M>>k&1)c+=g.w[k];return c;}
ll phi(const G&g,U a,U b,U c){ll r=0;for(int k=0;k<g.m;k++)r+=g.w[k]*H6[(a>>k&1)+(b>>k&1)+(c>>k&1)];return r;}
R solve(const G&g,bool needNE,size_t cap=14000){R r; r.ok=false; vector<U>P[3]; for(int i=0;i<3;i++){paths(g,g.s[i],g.t,1u<<g.s[i],0,P[i]); if(P[i].empty())return r;}
 if(P[0].size()*P[1].size()*P[2].size()>cap)return r;
 int S=1<<g.m; static vector<ll> C; C.assign(S,0); for(int M=1;M<S;M++){int k=__builtin_ctz(M);C[M]=C[M&(M-1)]+g.w[k];}
 ll bp=LLONG_MAX; r.cN=0;r.opt=LLONG_MAX;r.ne=LLONG_MAX;
 for(U a:P[0])for(U b:P[1])for(U c:P[2]){U un=a|b|c,al=a&b&c,tw=((a&b)|(a&c)|(b&c)); ll cc=C[un]; ll ph=6*C[un]+3*C[tw]+2*C[al]; if(cc<r.opt){r.opt=cc;r.O=un;} if(ph<bp||(ph==bp&&cc>r.cN)){bp=ph;r.cN=cc;r.N[0]=a;r.N[1]=b;r.N[2]=c;}
  if(needNE&&cc<r.ne){ bool ne=true; U q[3]={a,b,c}; for(int i=0;i<3&&ne;i++){U x=q[(i+1)%3],y=q[(i+2)%3]; auto sh=[&](U p){return 6*C[p&~(x|y)]+3*C[p&(x^y)]+2*C[p&x&y];}; ll me=sh(q[i]); for(U z:P[i])if(sh(z)<me){ne=false;break;}} if(ne)r.ne=cc;} }
 r.ok=true;return r;}
// class check
long long nch=0;
bool conn(const G&g,U M){U v=1u<<g.t;bool ch=true;while(ch){ch=false;for(int k=0;k<g.m;k++)if(M>>k&1){bool a=v>>g.u[k]&1,b=v>>g.v[k]&1;if(a!=b){v|=1u<<g.u[k]|1u<<g.v[k];ch=true;}}}for(int i=0;i<3;i++)if(!(v>>g.s[i]&1))return false;return true;}
U simplewalk(const G&g,const vector<int>&seq,int s){ // loop-erase
 vector<int>V={s},E;int x=s;for(int k:seq){int y=g.u[k]+g.v[k]-x;auto it=find(V.begin(),V.end(),y);if(it!=V.end()){int p=it-V.begin();V.resize(p+1);E.resize(p);}else{V.push_back(y);E.push_back(k);}x=y;}U M=0;for(int k:E)M|=1u<<k;return M;}
vector<int> order(const G&g,U M,int s,int t){vector<int>r;int x=s;U left=M;while(x!=t){bool f=false;for(int k=0;k<g.m;k++)if((left>>k&1)&&(g.u[k]==x||g.v[k]==x)){left&=~(1u<<k);x=g.u[k]+g.v[k]-x;r.push_back(k);f=true;break;}if(!f){puts("ORDER?");exit(1);}}return r;}
void classcheck(const G&g,const R&r){U O=r.O;for(int k=0;k<g.m;k++)if(O>>k&1)if(conn(g,O&~(1u<<k)))O&=~(1u<<k);
 if(cost(g,O)!=r.opt){puts("OPT tree cost mismatch");exit(1);} U Op[3];for(int i=0;i<3;i++){G h=g;vector<U>o;h.m=0;vector<int>id;for(int k=0;k<g.m;k++)if(O>>k&1){h.u[h.m]=g.u[k];h.v[h.m]=g.v[k];h.m++;id.push_back(k);}paths(h,g.s[i],g.t,1u<<g.s[i],0,o);if(o.size()!=1){puts("NOT TREE");exit(1);}Op[i]=0;for(int j=0;j<h.m;j++)if(o[0]>>j&1)Op[i]|=1u<<id[j];}
 int pair=-1; for(int k=0;k<g.m;k++)if(O>>k&1){int S=(Op[0]>>k&1)|(Op[1]>>k&1)<<1|(Op[2]>>k&1)<<2;if(!S){puts("EMPTY CLASS");exit(1);}if(__builtin_popcount(S)==2){if(pair>=0&&pair!=S){puts("NOT LAMINAR");exit(1);}pair=S;}}
 ll pN=phi(g,r.N[0],r.N[1],r.N[2]); static const double Hd[1]={0};(void)Hd;
 for(int c=0;c<64;c++){int ch[3]={c&3,c>>2&3,c>>4&3};U q[3];ll bound=0;U ln[3],lo[3];for(int i=0;i<3;i++){int j=ch[i];ln[i]=j==3?0:r.N[j];lo[i]=j==i?0:j==3?Op[i]:Op[i]^Op[j];vector<int>w;int mid=j==3?g.t:g.s[j];if(lo[i]){w=order(g,lo[i],g.s[i],mid);}if(ln[i]){auto z=order(g,ln[i],mid,g.t);w.insert(w.end(),z.begin(),z.end());}q[i]=simplewalk(g,w,g.s[i]);}
  for(int k=0;k<g.m;k++)bound+=g.w[k]*(H6[(ln[0]>>k&1)+(ln[1]>>k&1)+(ln[2]>>k&1)]+H6[(lo[0]>>k&1)+(lo[1]>>k&1)+(lo[2]>>k&1)]);
  ll p=phi(g,q[0],q[1],q[2]); if(!(pN<=p&&p<=bound)){printf("STEP FAIL ch=%d%d%d %lld %lld %lld\n",ch[0],ch[1],ch[2],pN,p,bound);exit(1);} nch++;}
}
void dump(const G&g){printf(" t=%d s=%d,%d,%d edges",g.t,g.s[0],g.s[1],g.s[2]);for(int k=0;k<g.m;k++)printf(" %d-%d:%lld",g.u[k],g.v[k],g.w[k]);puts("");}
G gen(){G g;g.n=rnd(3,7);g.m=rnd(g.n-1,min(12,g.n+5));int W=(int[]){1,2,5,30,1000}[rnd(0,4)];int zero=rnd(0,3);for(int k=0;k<g.m;k++){if(k<g.n-1){g.u[k]=k+1;g.v[k]=rnd(0,k);}else{g.u[k]=rnd(0,g.n-1);do g.v[k]=rnd(0,g.n-1);while(g.v[k]==g.u[k]);}g.w[k]=zero==0&&rnd(0,3)==0?0:rnd(1,W);}
 g.t=rnd(0,g.n-1);for(int i=0;i<3;i++)g.s[i]=rnd(0,g.n-1);return g;}
int main(int c,char**v){(void)c;rng.seed(atoi(v[1]));double T=atof(v[2]);int mode=atoi(v[3]);auto t0=chrono::steady_clock::now();auto el=[&]{return chrono::duration<double>(chrono::steady_clock::now()-t0).count();};
 ll cnt=0,bad=0,deg=0;double best=0;G bg{};
 auto test=[&](const G&g,const R&r){cnt++;if(92*r.cN>141*r.opt){bad++;puts("COUNTEREXAMPLE");dump(g);} };
 if(mode==0){while(el()<T){G g=gen();R r=solve(g,true,6000);if(!r.ok)continue;test(g,r);if(r.ne>r.cN){puts("bestNE>cN ?!");exit(1);}if(g.s[0]==g.s[1]||g.s[0]==g.t||g.s[1]==g.t||g.s[2]==g.t||g.s[1]==g.s[2]||g.s[0]==g.s[2])deg++;classcheck(g,r);if(r.opt>0){double x=(double)r.cN/r.opt;if(x>best){best=x;bg=g;}}}
  printf("random: graphs=%lld (degenerate terminals %lld) deviation checks=%lld violations=%lld max c(N)/OPT=%.6f\n",cnt,deg,nch,bad,best);dump(bg);}
 else{double top=0;G tg{};ll starts=0;vector<double>fin;while(el()<T){starts++;G g;R r;do{g=gen();while(g.m<12&&rnd(0,1)){g.u[g.m]=rnd(0,g.n-1);do g.v[g.m]=rnd(0,g.n-1);while(g.v[g.m]==g.u[g.m]);g.m++;}for(int k=0;k<g.m;k++)g.w[k]=rnd(1,100000);if(mode==3){int E[10][2]={{0,1},{1,3},{1,4},{2,5},{0,6},{2,6},{4,5},{3,5},{2,3},{0,4}};double Wt[10]={14/115.,3/23.,3/23.,117/460.,59/460.,27/115.,12/23.,12/23.,363/920.,22/115.},D[10]={22/115.,10/161.,10/161.,9/115.,421/805.,-738/805.,-282/161.,-282/161.,-1273/1610.,-678/805.};g.n=7;g.m=10;for(int k=0;k<10;k++){g.u[k]=E[k][0];g.v[k]=E[k][1];g.w[k]=llround(1e6*(Wt[k]+1e-4*D[k]));}g.t=5;g.s[0]=4;g.s[1]=6;g.s[2]=3;while(g.m<12){g.u[g.m]=rnd(0,6);do g.v[g.m]=rnd(0,6);while(g.v[g.m]==g.u[g.m]);g.w[g.m++]=rnd(300000,1000000);}}r=solve(g,mode==2,4000);}while(!r.ok);
   auto val=[&](const R&r){return r.opt?(double)(mode!=2?r.cN:r.ne)/r.opt:0.;};double cur=val(r);int stall=0;double Tm=.02;while(stall<2500&&el()<T){G h=g;int q=rnd(0,9);if(q==0){int k=rnd(0,h.m-1);h.u[k]=rnd(0,h.n-1);do h.v[k]=rnd(0,h.n-1);while(h.v[k]==h.u[k]);}else if(q==1){h.s[rnd(0,2)]=rnd(0,h.n-1);}else{int z=rnd(1,3);double sc=pow(10,-rnd(0,3));while(z--){int k=rnd(0,h.m-1);double f=1+sc*((double)(rng()%2001)/1000-1);h.w[k]=max(0LL,min(1000000LL,(ll)llround(h.w[k]*f)+rnd(-2,2)));}}
     R s=solve(h,mode==2,4000);if(!s.ok)continue;test(h,s);double nv=val(s);Tm*=.999;if(nv>cur+1e-9)stall=0;else stall++;if(nv>=cur||(double)(rng()%1000000)/1e6<exp((nv-cur)/max(Tm,1e-7))){g=h;cur=nv;}if(cur>top){top=cur;tg=g;}}fin.push_back(cur);}
  sort(fin.rbegin(),fin.rend());printf("climb mode %d: starts=%lld evals=%lld violations=%lld best=%.6f (141/92=%.6f) top finals:",mode,starts,cnt,bad,top,141./92);for(size_t i=0;i<fin.size()&&i<8;i++)printf(" %.5f",fin[i]);puts("");dump(tg);}
}
