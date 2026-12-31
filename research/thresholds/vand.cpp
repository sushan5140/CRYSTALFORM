// Interval Vandermonde sums grouped by choices of the high line.
#include <gmpxx.h>
#include <iostream>
#include <cassert>
using namespace std;
constexpr int prec=512;
const mpz_class unit=mpz_class(1)<<prec;
struct V {
 mpz_class l=unit,h=unit; int sign=1;
 V operator*(const V &x) const {
    V y;
    y.l=(l*x.l)>>prec; y.h=((h*x.h)>>prec)+1;
    y.sign=sign*x.sign;return y;
 }
};
V readv(const mpz_class &S){
 mpz_class a,b;cin>>a>>b;assert(cin&&a<=b&&a*b>0);V v;
 if(a<0){v.sign=-1;mpz_class t=-a;a=-b;b=t;}
 v.l=(a<<prec)/S; v.h=(b<<prec)/S+1;return v;
}
V E[40],gaps[40][40];
int ids[20],n;
struct Group {V a[256];};
Group pr[20][2][3];
mpz_class low[2][20],high[2][20];
void walk(int k,int mask,int count,int d,const V& val){
 if(k==n){
   if(val.sign==1){low[d][count]+=val.l;high[d][count]+=val.h;}
   else{low[d][count]-=val.h;high[d][count]-=val.l;}
   return;
 }
 for(int j=0;j<2;j++){
   V t=val;
   for(int b=0;b<=max(0,k-1)/8;b++) t=t*pr[k][j][b].a[(mask>>(8*b))&255];
   bool sp=ids[k]==0;
   walk(k+1,mask|(j<<k),count+(sp?0:j),sp?j:d,t);
 }
}
int main(){
 int m;mpz_class S;cin>>m>>S;assert(m<=40);
 for(int i=0;i<m;i++)E[i]=readv(S);
 for(int i=0;i<m;i++)for(int j=0;j<m;j++)if(i!=j)gaps[i][j]=readv(S);
 while(cin>>n){
   assert(n>0&&n<=19);
   for(int i=0;i<n;i++){
     cin>>ids[i];assert(cin&&ids[i]>=0&&2*ids[i]+1<m);
     for(int j=0;j<=1;j++)for(int b=0;b<=max(0,i-1)/8;b++){
       int t=2*ids[i]+j;
       V* p=pr[i][j][b].a; p[0]=b?V():E[t];
       for(int r=b*8;r<min(i,b*8+8);r++){
          int d=1<<(r-b*8);
          for(int z=0;z<d;z++){
             p[z+d]=p[z]*gaps[t][2*ids[r]+1];p[z]=p[z]*gaps[t][2*ids[r]];
          }
       }
     }
   }
   for(int d:{0,1})for(int k=0;k<=n;k++)low[d][k]=high[d][k]=0;
   walk(0,0,0,0,V());
   for(int d:{0,1})for(int k=0;k<=n;k++)cout<<low[d][k]<<" "<<high[d][k]<<" ";
   cout<<endl;
 }
}
