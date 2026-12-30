// Exhaustive two-orientation, full-length thresholded edit-distance audit.
// Input is the previously observed reference background only. Output consists
// of indices of related backgrounds for the custodian, never sequences.
#include <algorithm>
#include <iostream>
#include <string>
#include <array>
#include <vector>
#include <map>
#include <set>
#include <utility>
using namespace std;
const int N=170, K=34, LOCAL=40;
int bounded(const string& a,const string& b) {
    int x[N+2],y[N+2],*prev=x,*cur=y;
    for(int j=0;j<=N;j++)prev[j]=j;
    for(int i=1;i<=N;i++){
        int lo=max(1,i-K),hi=min(i+K,N);
        cur[lo-1]=lo==1?i:K+1;
        int low=K+1;
        for(int j=lo;j<=hi;j++){
            int v=min(prev[j-1]+int(a[i-1]!=b[j-1]),1+min(cur[j-1],prev[j]));
            cur[j]=v; low=min(low,v);
        }
        cur[hi+1]=K+1;
        if(low>K)return K+1;
        swap(prev,cur);
    }
    return min(K+1,prev[N]);
}
string rev(const string& a) {
    string r(a.rbegin(),a.rend());
    for(char& c:r){ if(c=='A')c='T';else if(c=='T')c='A';else if(c=='C')c='G';else if(c=='G')c='C';else throw 1; }
    return r;
}
int main(){
    vector<string> seq,rc;
    string s;
    while(cin>>s){if(s.size()!=N)return 2;seq.push_back(s);rc.push_back(rev(s));}
    if(seq.size()!=2170)return 3;
    const int n=seq.size();
    vector<unsigned char> shared(n*n);
    map<string,set<int>> words;
    for(int i=0;i<n;i++)
        for(int j=0;j<=N-LOCAL;j++){
            auto k=min(seq[i].substr(j,LOCAL),rc[i].substr(N-LOCAL-j,LOCAL));
            for(auto before:words[k])if(before!=i)shared[before*n+i]=1;
            words[k].insert(i);
        }
    vector<int> dist(n*n,K+1);
    #pragma omp parallel for schedule(dynamic,2) num_threads(2)
    for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
        int d=min(bounded(seq[i],seq[j]),bounded(seq[i],rc[j]));
        dist[i*n+j]=d;
    }
    for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
        int d=dist[i*n+j];
        if(d<=K||shared[i*n+j])
            cout<<i<<" "<<j<<" "<<d<<" "<<int(shared[i*n+j])<<"\n";
    }
}
