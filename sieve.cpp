// Independent finite check for the bound from the Cyclic.Global argument.
// C++17 with GMP. No floating point quantity can cause rejection of a solution.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>
#include <gmpxx.h>
using namespace std;
using I=long long; using Wide=__int128_t; using U=uint64_t;
I mod(I x,I p){x%=p;return x<0?x+p:x;}
void require(bool b){if(!b) throw logic_error("invariant");}
struct Vec {I x,y;};
Vec add(Vec u,Vec v,I t){return {u.x+t*v.x,u.y+t*v.y};}
Wide dot(Vec u,Vec v){return Wide(u.x)*v.x+Wide(u.y)*v.y;}
struct Basis {
    Vec u{1,0},v{0,1}; I det=1;
    void impose(I q,I A,I B){ // A*x + B*y == 0 (mod q)
        I a=mod(A*u.x+B*u.y,q),b=mod(A*v.x+B*v.y,q);
        if(gcd(a,q)!=1){swap(a,b);swap(u,v);}
        require(gcd(a,q)==1 && gcd(det,q)==1);
        I t=0;
        while((a*t+b)%q!=0) ++t;
        require(t<q);
        v=add(v,u,t);
        u={q*u.x,q*u.y};det*=q;
        while(true){
            if(dot(u,u)>dot(v,v)) swap(u,v);
            Wide n=dot(u,u),m=dot(u,v);
            if(2*m>=-n && 2*m<=n) break;
            I j=I((m+(m>0?n/2:-n/2))/n);
            v=add(v,u,-j);
        }
        require(dot(u,u)>0 && dot(v,v)>0);
        Wide D=Wide(u.x)*v.y-Wide(u.y)*v.x;
        require(D==det || D==-det);
    }
};
struct Filter{
    int q;
    vector<Vec> lines;
    double score()const{return log(max(1.,double(lines.size())))/log(q);}
};
struct Powers{
    int q,p;
    vector<int> values;
    Powers(int prime, int Q, int k):q(Q),p(prime),values(q,1){
        for(int i=0;i<q;++i)for(int j=0;j<k;++j)values[i]=values[i]*i%q;
    }
    Filter filter(I a,I b,I c)const{
        // a*x^k + b*y^k + c*z^k = 0; x,y,z pairwise coprime.
        vector<bool> any(q),unit(q);
        for(int i=0;i<q;++i){
            I r=mod(-c*values[i],q);
            any[r]=true;
            if(i%p)unit[r]=true;
        }
        Filter f{q,{}};
        for(int t=0;t<q;++t){
            // x unit: divide by x^k, take t=y/x and z'=z/x.
            if((t%p?any:unit)[mod(a+b*values[t],q)])f.lines.push_back({-t,1});
            // x nonunit: y,z units. Divide by y^k and take t=x/y.
            if(t%p==0 && unit[mod(a*values[t]+b,q)])f.lines.push_back({1,-t});
        }
        return f;
    }
};
int radical(int a){
    int r=1;
    for(int i=2;i<=a;++i)if(a%i==0){r*=i;while(a%i==0)a/=i;}
    return r;
}
mpz_class power(int x,int k){mpz_class v;mpz_ui_pow_ui(v.get_mpz_t(),x,k);return v;}
int height(int a,int b,int c,int k){
    mpz_class D=gcd(a,b)*gcd(b,c)*gcd(a,c);
    mpz_class limit=power(2,114)*D*power(radical(a*b*c),13)-1;
    mpz_class h;
    mpz_root(h.get_mpz_t(),limit.get_mpz_t(),k);
    require(h<=6000000 && power(h.get_si(),k)<=limit && power(h.get_si()+1,k)>limit);
    return h.get_si();
}
struct Run{
    int k,H=0,a=0,b=0,c=0;
    long long cases=0,plain=0,lines=0,checks=0,hits=0;
    int maximum=0;
    bool cross=false, planted=false;
    vector<Powers> residue;
    vector<Filter> selected;
    vector<U> P{0};
    vector<unsigned char> table;
    explicit Run(int exponent):k(exponent){
        for(int p=2;p<=450;++p){
            bool prime=true;
            for(int j=2;j*j<=p;++j) if(p%j==0)prime=false;
            if(!prime)continue;
            int q=p;
            while(k%q==0)q*=p;
            if(q<=450 && (p<25||gcd(p-1,k)>1||q>p))residue.emplace_back(p,q,k);
        }
    }
    void point(int x,int y){
        if(x==y||((x|y)&1)==0)return;
        ++checks;
        U need=-(U(a)*P[x]+U(b)*P[y]);
        if(!table[(need*U(0x9e3779b97f4a7c15ULL)) & (table.size()-1)])return;
        if(gcd(x,y)!=1)return;
        mpz_class s=-a*power(x,k)-b*power(y,k);
        if(s==0 || (s>0)!=(c>0) || s%c!=0)return;
        s/=c;
        mpz_class r;
        if(mpz_root(r.get_mpz_t(),s.get_mpz_t(),k) && r<=H && r!=x && r!=y){
            if(!planted)cerr<<"FOUND "<<k<<" "<<a<<"*"<<x<<"^k + "<<b<<"*"<<y<<"^k + "<<c<<"*"<<r<<"^k\n";
            if(planted && x==1 && y==2 && r==3)plantedOK=true;
            ++hits;
        }
    }
    void enumerate(Basis L,size_t i){
        if(i!=selected.size()){
            auto &f=selected[i];
            for(Vec w:f.lines){
                Basis B=L;B.impose(f.q,w.x,w.y);enumerate(B,i+1);
            }
            return;
        }
        ++lines;
        // x,y = m*u + n*v; determinant bounds both coefficients.
        I r=I(Wide(H)*(abs(L.u.x)+abs(L.u.y))/L.det);
        I s=I(Wide(H)*(abs(L.v.x)+abs(L.v.y))/L.det);
        for(I n=-r;n<=r;++n){
            I lim=(n==0?min(s,1LL):s); // otherwise m divides both x and y
            for(I m=-lim;m<=lim;++m){
                I x=m*L.u.x+n*L.v.x,y=m*L.u.y+n*L.v.y;
                if(1<=x&&x<=H&&1<=y&&y<=H)point(x,y);
            }
        }
    }
    bool plantedOK=false;
    void search(int A,int B,int C,int h){
        if(cross){std::swap(A,C); std::swap(A,B);}
        a=A;b=B;c=C;H=h;++cases;maximum=max(maximum,h);
        while(P.size()<=size_t(h)){
            U i=P.size(),u=1;
            for(int j=0;j<k;++j)u*=i;
            P.push_back(u);
        }
        selected.clear();
        if(h>=(cross?750:380)){
            vector<Filter> candidates;
            for(auto& R:residue){
                Filter f=R.filter(a,b,c);
                if(f.lines.empty())return;
                if(f.lines.size()<size_t(f.q)) candidates.push_back(std::move(f));
            }
            sort(candidates.begin(),candidates.end(),[](auto &s,auto &t){
                if(s.score()==t.score())return s.q<t.q;
                return s.score()<t.score();
            });
            I D=1;
            for(auto& f:candidates){
                if(D*f.q>I(h)*h/(cross?19:3))continue;
                D*=f.q; selected.push_back(std::move(f));
            }
        }
        // Only a necessary membership test. Deliberately use low bits modulo 2^b.
        size_t m=256;while(m<8u*H) m*=2;
        table.assign(m,0);
        for(int j=1;j<=H;++j)table[(U(c)*P[j]*U(0x9e3779b97f4a7c15ULL))&(m-1)]=1;
        if(cross)std::fill(table.begin(),table.end(),1); // verify all survivors by GMP
        if(selected.empty()){
            ++plain;
            for(int x=1;x<=H;++x)for(int y=1;y<=H;++y)point(x,y);
        }else enumerate(Basis{},0);
    }
    void run(){
        for(int i=1;3*i<k;++i)for(int j=i;i+2*j<k;++j)for(int l=j;i+j+l<k;++l){
            if(gcd(i,gcd(j,l))>1)continue;
            if(k<=7 && i==1&&j==1&&l<=2)continue; // FLT and Darmon--Merel
            int h=height(i,j,l,k);
            if(power(h,k)>(i+j+l-1)*power(h-1,k))continue;
            search(i,j,-l,h);
            if(j!=l)search(i,l,-j,h);
            if(i!=j)search(j,l,-i,h);
        }
        cout<<k<<','<<cases<<','<<maximum<<','<<plain<<','<<lines<<','<<checks<<','<<hits<<endl;
        require(!hits);
    }
};
int main(int argc,char**argv){
    if(argc>1 && string(argv[1])=="--test"){
        for(int k=6;k<=18;++k){
            Run r(k);r.planted=true;
            r.search(int(mpz_class(power(3,k)-power(2,k)).get_si()),1,-1,1200);
            require(r.plantedOK);
        }
        cout<<"13 planted identities recovered."<<endl;
        return 0;
    }
    cout<<"k,sign_cases,max_base,direct_cases,lattices,tested_pairs,solutions"<<endl;
    int first=argc>1?stoi(argv[1]):6,last=argc>2?stoi(argv[2]):77;
    require(first>=6 && first<=last && last<=77);
    for(int k=first;k<=last;++k){
        Run r(k); r.cross=(argc>3 && string(argv[3])=="--cross");
        r.run();
    }
}
