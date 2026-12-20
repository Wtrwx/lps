// Independent verification. Enumerate individual signed terms in descending order.
#include <gmpxx.h>
#include <vector>
#include <iostream>
#include <stdexcept>
#include <algorithm>
using namespace std;
struct Check {
    int H,k,N;
    vector<mpz_class> powers,target;
    vector<vector<mpz_class>> times;
    unsigned long long count=0,found=0;
    Check(int H,int k,int n):H(H),k(k),N(n),powers(H+1,1),target(n+1),
        times(n+1,vector<mpz_class>(H+1)){
        powers[0]=0;
        for(int j=1;j<=H;j++){
            for(int i=0;i<k;i++)powers[j]*=j;
            for(int i=1;i<=N;i++)times[i][j]=powers[j]*i;
        }
    }
    void step(int n,int last,int sign){
        count++;
        if(target[n]==0){found++;return;}
        if(!n)return;
        for(int j=last;j>0;j--){
            if(mpz_cmpabs(target[n].get_mpz_t(),times[n][j].get_mpz_t())>0)break;
            for(int s:{1,-1}){
                if(j==last && sign!=s)continue;
                auto &v=target[n-1];
                if(s==1)v=target[n]-powers[j];else v=target[n]+powers[j];
                // Once a sign at j is chosen, all opposite terms are <= j-1.
                int limit=sgn(v)==s?j:j-1;
                if(mpz_cmpabs(v.get_mpz_t(),times[n-1][limit].get_mpz_t())<=0)
                    step(n-1,j,s);
            }
        }
    }
    void run(){
        for(int j=2;j<=H;j++){
            target[N-1]=powers[j];step(N-1,j,-1);
        }
        cout<<H<<','<<k<<','<<N<<','<<count<<','<<found<<endl;
    }
};
int main(int argc,char** argv){
    if(argc<4)return 2;
    cout<<"height,k,terms,nodes,hits"<<endl;
    for(int k=stoi(argv[2]);k<=stoi(argv[3]);k++)
        Check(stoi(argv[1]),k,argc>4?stoi(argv[4]):k-1).run();
}
