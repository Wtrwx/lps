// Four signed rational fifth powers, no opposite pair. Two pair ratios bounded.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>
#include <stdexcept>
using namespace std;
using Bits=uint64_t;
using I=long long;
struct Ratio{int m,n,a,b;};
struct Mod {
  int p;
  vector<int> inv;
  vector<unsigned char> good;
  vector<Bits> lookup;
  int nOK=0;
  explicit Mod(int P):p(P),inv(p),good(p*p){
    for(int i=1;i<p;i++)for(int j=1;j<p;j++)if(i*j%p==1)inv[i]=j;
    vector<int> f(p);
    for(int i=0;i<p;++i){I z=I(i)*i%p;f[i]=z*z*i%p;}
    for(int i=0;i<p;++i)for(int j=0;j<=i;++j){
      for(int x=0;x<p;++x){
        I val=f[(1-x-i-j+3*p)%p]+f[(1-x+i+j+p)%p]+
              f[(1+x-i+j+p)%p]+f[(1+x+i-j+p)%p];
        if(val%p==0){
          good[i*p+j]=good[j*p+i]=1;nOK+=(i==j?1:2);break;
        }
      }
    }
  }
  int value(Ratio a)const{
    return a.b%p==0?p:a.a*inv[a.b%p]%p;
  }
  bool test(int i,int j)const{return i==p||j==p||good[i*p+j];}
  double score()const{return (nOK+2.*p+1)/((p+1.)*(p+1.));}
};
vector<Ratio> candidates(int N){
  // A factor p!=5, p!=1 mod 5 occurs in m or n to exponent 0 mod 4.
  // At 5 the exponent may also be 3 mod 4.
  vector<int> allowed;
  for(int i=1;i<=N;i++){
    int h=i;
    bool ok=true;
    for(int p=2;p*p<=h;p++)if(h%p==0){
      int v=0;while(h%p==0){h/=p;++v;}
      if(p%5!=1 && v%4 && !(p==5&&v%4==3)){ok=false;break;}
    }
    if(h>1 && h%5!=1)ok=false;
    if(ok)allowed.push_back(i);
  }
  vector<Ratio> C;
  for(int n:allowed)for(int m:allowed){
    if(m>=n)break;
    if(gcd(m,n)!=1 || m*n%3==2)continue;
    int g=gcd(n+m,n-m);
    C.push_back({m,n,(n+m)/g,(n-m)/g});
  }
  return C;
}
int main(int argc,char**argv){
  int N=argc>=2?stoi(argv[1]):5000, maxp=argc>=3?stoi(argv[2]):211;
  if(N<2||N>45000||maxp<20||maxp>997)return 2;
  auto C=candidates(N);
  int n=int(C.size()),blocks=(n+63)/64;
  vector<Mod> mods;
  for(int p=7;p<=maxp;p+=2){
    bool prime=true;
    for(int j=2;j*j<=p;j++)if(p%j==0)prime=false;
    if(prime)mods.emplace_back(p);
  }
  sort(mods.begin(),mods.end(),[](const Mod& a,const Mod& b){return a.score()<b.score();});
  int prefix=min(12,int(mods.size()));
  cerr<<"N "<<N<<"  ratios "<<n<<"  pairs "<<I(n)*(n+1)/2<<"  primes "<<mods.size()<<endl;
  for(int k=0;k<prefix;k++){
    auto& M=mods[k];
    cerr<<M.p<<"("<<M.score()<<") ";
    M.lookup.assign((M.p+1)*blocks,~Bits(0));
    for(int j=0;j<n;++j){
      int v=M.value(C[j]);
      if(v==M.p)continue;
      Bits bit=Bits(1)<<(j%64);
      for(int i=0;i<M.p;++i)if(!M.test(i,v))
        M.lookup[i*blocks+j/64]&=~bit;
    }
  }
  cerr<<endl;
  I follow=0,hits=0;
  vector<const Bits*> rows(prefix);
  vector<int> res(mods.size());
  for(int i=0;i<n;i++){
    for(int k=0;k<int(mods.size());k++){
      auto& M=mods[k];res[k]=M.value(C[i]);
      if(k<prefix)rows[k]=M.lookup.data()+res[k]*blocks;
    }
    for(int t=0;t<=i/64;t++){
      Bits z=~Bits(0);
      if(t==i/64)z>>=63-i%64;
      for(int k=0;k<prefix;k++){
        z&=rows[k][t];
        if(!z)break;
      }
      while(z!=0){
        int j=t*64+__builtin_ctzll(z);z&=z-1;
        if(C[i].b%5&&C[j].b%5)continue;
        follow++;
        bool ok=true;
        for(int k=prefix;k<int(mods.size());k++){
          auto& M=mods[k];
          if(!M.test(res[k],M.value(C[j]))){ok=false;break;}
        }
        if(ok){
          hits++;
          cout<<C[i].m<<','<<C[i].n<<','<<C[j].m<<','<<C[j].n<<'\n';
        }
      }
    }
  }
  cerr<<"second stage "<<follow<<"  surviving "<<hits<<endl;
}
