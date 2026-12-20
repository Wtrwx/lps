// Exact signed search. The input bound is inclusive. No floating-point operations.
#include <gmpxx.h>
#include <iostream>
#include <vector>
#include <algorithm>
#include <stdexcept>
using namespace std;
struct Search {
    int h,k,budget;
    unsigned long long calls=0,hits=0;
    vector<mpz_class> p,rem;
    vector<vector<mpz_class>> bound;
    vector<int> coeff;
    Search(int H,int K,int N) : h(H),k(K),budget(N),p(H+1),rem(H+1),
        bound(H+1,vector<mpz_class>(N+1)),coeff(H+1) {
        for(int j=1;j<=h;j++){
            mpz_ui_pow_ui(p[j].get_mpz_t(),j,k);
            for(int n=1;n<=budget;++n) bound[j][n]=bound[j][n-1]+p[j];
        }
    }
    void found(int start){
        ++hits;
        mpz_class s=0;
        int total=0;
        cerr<<"relation k="<<k;
        for(int i=start;i<=h;++i)if(coeff[i]){
            cerr<<" "<<coeff[i]<<"*"<<i<<"^"<<k;
            s+=coeff[i]*p[i];
            total+=abs(coeff[i]);
        }
        cerr<<"\n";
        if(s!=0||!total||total>budget) throw logic_error("bad witness");
    }
    void walk(int j,int n){
        ++calls;
        // rem[j] is the signed target to be represented by bases <= j.
        if(rem[j]==0){found(j+1);return;}
        if(j==1){coeff[1]=rem[j].get_si();found(1);return;}
        mpz_class &v=rem[j-1];
        v=rem[j];
        if(mpz_cmpabs(v.get_mpz_t(),bound[j-1][n].get_mpz_t())<=0){coeff[j]=0;walk(j-1,n);}
        int sign=sgn(rem[j]);
        for(int dir:{sign,-sign}){
            v=rem[j];
            for(int t=1;t<=n;++t){
                if(dir>0)v-=p[j]; else v+=p[j];
                if(mpz_cmpabs(v.get_mpz_t(),bound[j-1][n-t].get_mpz_t())<=0){
                    coeff[j]=dir*t;walk(j-1,n-t);
                } else if(sgn(v)!=dir)break;
            }
        }
    }
    void run(){
        // Either side may have the maximum. Choose the negative sign there.
        for(int i=2;i<=h;++i){
            for(int t=1;t<budget && bound[i][t]<=bound[i-1][budget-t];++t){
                coeff[i]=-t;rem[i-1]=bound[i][t];walk(i-1,budget-t);
            }
            coeff[i]=0;
        }
        cout<<h<<','<<k<<','<<budget<<','<<calls<<','<<hits<<endl;
    }
};
int main(int argc,char**argv){
    if(argc<2||argc>5) return 2;
    int H=stoi(argv[1]),K=argc>2?stoi(argv[2]):4,U=argc>3?stoi(argv[3]):10000;
    if(H<2||K<2||K>U) return 2;
    cout<<"height,k,terms,nodes,hits"<<endl;
    for(int k=K;k<=U;++k){
        int n=argc>4?stoi(argv[4]):k-1;
        Search s(H,k,n);
        s.run();
        if(argc==2 && k>=H+1 && s.calls==0) break;
    }
}
