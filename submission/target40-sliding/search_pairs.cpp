// Find a c-dim subspace Z of the row annihilator P (dim d, vectors in GF2^{7w})
// such that many (plane<g,h>, v) have g(x)v and h(x)v in Z^perp, and those pairs span Z^perp.
#include <bits/stdc++.h>
using namespace std; typedef uint64_t u64; typedef uint32_t u32;
int w,d,c; vector<array<u32,8>> P; // P[i][bit] chunk
u64 al[7][32]; // al[i][j]: d-bit vector of z_i(e_i (x) e_j)
struct T{uint8_t g,h;u32 v;u64 a,b;};
u64 alpha(int g,u32 v){u64 r=0;for(int i=0;i<7;i++)if(g>>i&1)for(u32 x=v;x;x&=x-1)r^=al[i][__builtin_ctz(x)];return r;}
vector<pair<int,int>> PL;
vector<T> enumerate(const vector<u64>&Z){
  int k=Z.size(); static thread_local vector<array<u32,128>> C; C.assign(k,{});
  for(int t=0;t<k;t++){u32 ch[7]={};for(u64 x=Z[t];x;x&=x-1){int i=__builtin_ctzll(x);for(int q=0;q<7;q++)ch[q]^=P[i][q];}
    for(int g=1;g<128;g++)C[t][g]=C[t][g&(g-1)]^ch[__builtin_ctz(g)];}
  vector<T> out;
  for(auto [g,h]:PL){u32 row[32];int piv[32],r=0; // rref
    for(int s=0;s<2*k&&r<w;s++){u32 x=C[s>>1][s&1?h:g];for(int i=0;i<r;i++)if(x>>piv[i]&1)x^=row[i];
      if(!x)continue;int p=__builtin_ctz(x);for(int i=0;i<r;i++)if(row[i]>>p&1)row[i]^=x;row[r]=x;piv[r++]=p;}
    if(r==w)continue; u32 pm=0;for(int i=0;i<r;i++)pm|=1u<<piv[i];
    vector<u32> ns;for(int j=0;j<w;j++)if(!(pm>>j&1)){u32 v=1u<<j;for(int i=0;i<r;i++)if(row[i]>>j&1)v|=1u<<piv[i];ns.push_back(v);}
    if(ns.size()>12)continue;
    for(u32 m=1;m<(1u<<ns.size());m++){u32 v=0;for(u32 x=m;x;x&=x-1)v^=ns[__builtin_ctz(x)];out.push_back({(uint8_t)g,(uint8_t)h,v,alpha(g,v),alpha(h,v)});}
  }
  return out;}
typedef bitset<256> B;
struct Span{B r[256];bool has[256]={};int n=0;
  bool red(B&x){for(int i=x._Find_first();i<256;i=x._Find_next(i))if(has[i])x^=r[i];else return true;return false;}
  bool add(B x){if(!red(x))return false;int i=x._Find_first();r[i]=x;has[i]=1;n++;return true;}
  void del(B x){}
};
B vec(int g,u32 v){B b;for(int i=0;i<7;i++)if(g>>i&1)for(u32 x=v;x;x&=x-1)b[i*w+__builtin_ctz(x)]=1;return b;}
int matroid(vector<T>&t,mt19937_64&R,int tries,vector<T>&best){
  int bst=0;for(int q=0;q<tries;q++){shuffle(t.begin(),t.end(),R);Span s;vector<T> p;
    for(auto&x:t){B a=vec(x.g,x.v),b=vec(x.h,x.v);if(!s.red(a))continue;if(!s.red(b))continue;B e=a;int i=e._Find_first();B f=b;if(f[i])f^=e;if(!s.red(f)||f==e)continue;
      // f reduced only up to its first pivot; check full independence
      s.r[i]=e;s.has[i]=1;B g=f;if(!s.red(g)){s.has[i]=0;continue;}s.n++;s.add(g);p.push_back(x);if(s.n==7*w-c)break;}
    if((int)p.size()>bst){bst=p.size();best=p;} if(2*bst>=7*w-c)break;}
  return bst;}
int main(int ac,char**av){ // file c seed seconds out
  ifstream f(av[1]);f>>w>>d;c=atoi(av[2]);u64 seed=atoll(av[3]);double lim=atof(av[4]);P.resize(d);for(auto&p:P)for(int i=0;i<7;i++)f>>p[i];
  for(int i=0;i<d;i++)for(int q=0;q<7;q++)for(int j=0;j<w;j++)if(P[i][q]>>j&1)al[q][j]|=1ull<<i;
  for(int g=1;g<128;g++)for(int h=g+1;h<128;h++)if((g^h)>h)PL.push_back({g,h});
  int NT=ac>6?atoi(av[6]):1;mutex mu;atomic<bool> stop{false};int gbest=0,gm=0;auto t0=chrono::steady_clock::now();
  auto el=[&]{return chrono::duration<double>(chrono::steady_clock::now()-t0).count();};
  u64 full=d==64?~0ull:(1ull<<d)-1;
  auto work=[&](int id){mt19937_64 R(seed*1000+id);
   while(!stop&&el()<lim){
    vector<u64> Z;{Span s;while((int)Z.size()<16){u64 x=R()&full;B b(x);if(s.add(b))Z.push_back(x);}}
    for(int k=16;k<=c&&!stop&&el()<lim;k++){
    if(k>16){Span s;for(u64 z:Z)s.add(B(z));u64 x;do x=R()&full;while(!s.add(B(x)));Z.push_back(x);}
    int cur=enumerate(Z).size(),stale=0;
    while(!stop&&el()<lim&&stale<(k<c?k:6*k)){
      // random basis change then drop one
      for(int q=0;q<3*k;q++){int i=R()%k,j=R()%k;if(i!=j)Z[i]^=Z[j];}
      u64 old=Z.back();Z.pop_back();auto t=enumerate(Z);int n=t.size();
      u64 bz=old;int bc=cur;
      auto cnt=[&](u64 z){int s=0;for(auto&x:t)s+=!((__builtin_popcountll(x.a&z)|__builtin_popcountll(x.b&z))&1);return s;};
      // quotient by Z: need z not in span Z
      Span zs;for(u64 z:Z)zs.add(B(z));
      u64 lz=old;int lc=cur;
      for(int it=0;it<(k<18?300:1500);it++){
        // constraints: keep random subset of triples satisfied by lz, then random others
        u64 rw[64];int pv[64],r=0;auto imp=[&](u64 a){for(int i=0;i<r;i++)if(a>>pv[i]&1)a^=rw[i];if(!a)return;int p=__builtin_ctzll(a);for(int i=0;i<r;i++)if(rw[i]>>p&1)rw[i]^=a;rw[r]=a;pv[r++]=p;};
        int cap=d-(int)Z.size()-1; int keep=it%3==0?0:cap-2-(int)(R()%14);
        int guard=0;
        while(r<cap-1&&guard++<400){auto&x=t[R()%n];if(r<keep){bool ok=!((__builtin_popcountll(x.a&lz)|__builtin_popcountll(x.b&lz))&1);if(!ok)continue;}imp(x.a);imp(x.b);}
        // nullspace, pick element outside Z
        u64 pm=0;for(int i=0;i<r;i++)pm|=1ull<<pv[i];u64 z=0;
        for(int j=0;j<d;j++)if(!(pm>>j&1)&&(R()&1)){z^=1ull<<j;for(int i=0;i<r;i++)if(rw[i]>>j&1)z^=1ull<<pv[i];}
        B zz(z);if(!z||!zs.red(zz))continue;
        int s=cnt(z);if(s>=lc||(it%3&&s>=lc-2&&R()%8==0)){lc=s;lz=z;}
        if(s>bc||(s==bc&&(R()&1))){bc=s;bz=z;}
        if(it%300==299){lz=bz;lc=bc;}
      }
      if(bc>cur)stale=0;else stale++;
      cur=bc;Z.push_back(bz);
      if(k==c&&cur>=(7*w-c)/2){auto t2=enumerate(Z);vector<T> b;int m=matroid(t2,R,30,b);lock_guard<mutex> l(mu);
        if(m>gm||(m==gm&&cur>gbest)){gm=m;gbest=cur;printf("%.0fs t%d c=%d triples=%d pairs=%d need=%d\n",el(),id,c,cur,m,(7*w-c)/2);fflush(stdout);}
        if(m*2>=7*w-c&&!stop){stop=true;ofstream o(av[5]);for(auto&x:b)o<<(int)x.g<<" "<<(int)x.h<<" "<<x.v<<"\n";}}
    }
    if(cur>gbest||k==c){lock_guard<mutex> l(mu);fprintf(stderr,"%.0fs k=%d triples=%d\n",el(),k,cur);}
    }
   }};
  vector<thread> th;for(int i=0;i<NT;i++)th.emplace_back(work,i);for(auto&x:th)x.join();return stop?0:1;}
