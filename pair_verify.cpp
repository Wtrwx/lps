// Independent verification with expanded quartics, a blocked bit sieve and integer arithmetic.
// No PARI/GP or precomputed candidates are required.
#include <vector>
#include <iostream>
#include <algorithm>
#include <numeric>
#include <cstdint>
using namespace std;
using I=long long;
using Word=uint64_t;
struct Point{int m,n;};
vector<int> primes(int maxval){
    vector<bool> keep(maxval+1,true);
    vector<int> list;
    for(int i=2;i<=maxval;++i){
        if(!keep[i])continue;
        list.push_back(i);
        for(int j=2*i;j<=maxval;j+=i)keep[j]=false;
    }
    return list;
}
vector<Point> points(int N){
    vector<bool> ok(N+1,true);
    for(int p:primes(N)){
        if(p%5==1)continue;
        for(int m=p;m<=N;m+=p){
            int j=m,v=0;
            while(j%p==0){j/=p;v++;}
            if(v%4!=0 && !(p==5 && v%4==3))ok[m]=false;
        }
    }
    vector<Point> L;
    for(int m=1;m<N;m++)if(ok[m]){
        for(int n=m+1;n<=N;n++)if(ok[n] && gcd(n,m)==1){
            if((n-m)%3==0 || m%3==0 || n%3==0)L.push_back({m,n});
        }
    }
    return L;
}
struct Quartic{
    int p;
    vector<int> inv;
    vector<unsigned char> table;
    vector<uint16_t> Z;
    explicit Quartic(int q,const vector<Point>&L):p(q),inv(q),table((p+1)*(p+1),1){
        for(int j=1;j<p;++j){
            int r=1;
            for(int e=0;e<p-2;e++)r=r*j%p;
            inv[j]=r;
        }
        for(int y=0;y<p;y++)for(int z=0;z<=y;z++){
            I s=(y*y+z*z)%p,t=y*z%p;
            I a=(-20*t)%p,b=(10+30*s)%p,c=(-20*t*(3+s))%p,d=(1+10*s+5*s*s+20*t*t)%p;
            bool can=false;
            for(I x=0;x<p&&!can;x++)
                can=((((5*x+a)*x+b)*x+c)*x+d)%p==0;
            table[y*(p+1)+z]=table[z*(p+1)+y]=can;
        }
        for(Point r:L){
            int den=(r.n-r.m)%p;
            Z.push_back(den?((r.n+r.m)*inv[den])%p:p);
        }
    }
    bool test(int y,int z)const{return table[y*(p+1)+z];}
};
int main(int argc,char**argv){
    int N=argc>1?stoi(argv[1]):45000;
    if(N>100000||N<2)return 2;
    auto L=points(N);
    int n=L.size();
    cerr<<n<<" ratios, "<<I(n)*(n+1)/2<<" pairs including repeated ratios."<<endl;
    vector<Quartic> Q;
    for(int p:primes(449))if(p>5)Q.emplace_back(p,L);
    constexpr int G=18,T=64;
    vector<vector<Word>> Masks(G);
    for(int k=0;k<G;k++)Masks[k].resize((Q[k].p+1)*T);
    I tested=0,survivors=0;
    for(int lo=0;lo<n;lo+=64*T){
        int hi=min(n,lo+64*T);
        for(int k=0;k<G;k++){
            auto &q=Q[k];
            auto &M=Masks[k];fill(M.begin(),M.end(),0);
            for(int v=0;v<=q.p;v++)for(int j=lo;j<hi;j++){
                if(q.test(v,q.Z[j]))M[v*T+(j-lo)/64]|=(Word(1)<<(j%64));
            }
        }
        for(int i=lo;i<n;i++){
            const Word* row[G];
            for(int k=0;k<G;k++)row[k]=Masks[k].data()+T*Q[k].Z[i];
            int end=min(i+1,hi)-lo;
            for(int col=0;col<(end+63)/64;col++){
                Word w=row[0][col]&row[1][col]&row[2][col]&row[3][col];
                w&=row[4][col]&row[5][col]&row[6][col]&row[7][col];
                if(!w)continue;
                for(int k=8;k<G;k++)w&=row[k][col];
                while(w){
                    int b=63-__builtin_clzll(w);
                    w^=Word(1)<<b;
                    int j=lo+64*col+b;
                    if(j>i)continue;
                    ++tested;
                    bool good=true;
                    for(size_t k=G;k<Q.size();k++){
                        auto& q=Q[k];
                        if(!q.test(q.Z[i],q.Z[j])){good=false;break;}
                    }
                    if(good){
                        ++survivors;
                        cout<<L[i].m<<","<<L[i].n<<","<<L[j].m<<","<<L[j].n<<endl;
                    }
                }
            }
        }
    }
    cerr<<"Tested after first 18 primes "<<tested<<", survivors "<<survivors<<endl;
}
