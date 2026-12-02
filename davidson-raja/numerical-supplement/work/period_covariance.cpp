// Periodic integrated Bernoulli covariance envelope for full factorial prefixes.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <stdexcept>
#include <vector>
using namespace std;using Z=__int128_t;using L=int64_t;
Z fld(Z x,Z y){if(y<=0)throw runtime_error("denominator");return x>=0?x/y:-((-x+y-1)/y);}
Z cl(Z x,Z y){return -fld(-x,y);}
string show(Z a){if(a<0)return "-"+show(-a);if(a<10)return string(1,'0'+int(a));return show(a/10)+char('0'+int(a%10));}
struct Term {int i,c;};struct Choice{vector<Term> terms;L pad=0;};
int main(int argc,char**argv){
 if(argc<10)throw runtime_error("grid X mesh periods delta k cutoffs...");
 const int g=atoi(argv[1]),X=atoi(argv[2]),m=atoi(argv[3]),P=atoi(argv[4]),d=atoi(argv[5]),k=atoi(argv[6]),n=argc-7;
 vector<int>a(n);for(int j=0;j<n;j++)a[j]=atoi(argv[7+j]);
 // With these bounds D <= 8,192,000. Even 2*mean*g*D^3 is below 2^124.
 if(n>6||n<2||g>16000||g<=0||X<100||X>1000000||m>512||P>1024||m<=0||P<=0||d>g||k<3||k>5)throw runtime_error("bounds");
 const L D=L(m)*g,mean=L(1000000000000LL);const Z scale=Z(1000000000000LL)*1000000000;
 map<int,int> idx,base;vector<int> freq;vector<Choice> rows;
 auto inc=[&](map<int,int>&M,int num,int numCoeff){num=abs(num);if(!idx.count(num)){idx[num]=freq.size();freq.push_back(num);}M[idx[num]]+=numCoeff;};
 auto bundle=[&](const map<int,int>&v){Choice c;for(auto [i,b]:v)if(b){c.terms.push_back({i,b});c.pad+=abs(b);}return c;};
 inc(base,2*d,-4);inc(base,2*g,-2);for(int u:a){inc(base,2*u,-2);inc(base,g-u,-2);inc(base,g+u,2);}
 auto common=bundle(base);
 for(int mask=0;mask<1<<(n-1);mask++){array<int,2>s{0,0};map<int,int>V,H;
  for(int i=0;i<n;i++){int j=(mask>>i)&1,sgn=j?1:-1;s[j]+=a[i];inc(H,g-a[i],2*sgn);inc(H,g+a[i],-2*sgn);
     for(int o=0;o<i;o++)if(((mask>>o)&1)==j){inc(V,a[i]-a[o],4);inc(V,a[i]+a[o],-4);}}
  for(int j=0;j<2;j++){int v=d+s[j],sign=j?1:-1;inc(H,2*v,sign);inc(H,2*(v-g),-sign);inc(V,2*v,1);inc(V,2*(v-g),1);}
  if(k==5){for(int sg:{-1,1}){auto z=V;for(auto [i,c]:H)z[i]+=sg*c;rows.push_back(bundle(z));}}
  else rows.push_back(bundle(V));
 }
 auto b3=[&](L x)->Z{return Z(x)*(x-D)*(2*x-D);};
 vector<L>vals(freq.size()),res(freq.size());for(unsigned j=0;j<freq.size();j++)res[j]=L(freq[j])*(L(X)*m)%D;
 vector<Z> denom(freq.size());for(unsigned j=0;j<freq.size();j++)denom[j]=6*Z(freq[j])*D*D*D;
 auto score=[&](const Choice&q){L v=q.pad;for(auto [j,c]:q.terms)v+=vals[j]*c;return v;};
 Z sum=0;L mx=0;
 for(L j=L(X)*m;j<L(X+g)*m;j++){
  for(unsigned i=0;i<freq.size();i++){int num=freq[i];if(!num){vals[i]=mean/(6*m);continue;}L u=res[i],v=(u+num)%D;res[i]=v;
    vals[i]=L(fld(Z(mean)*g*(b3(v)-b3(u)),denom[i]));}
  L best=INT64_MAX;for(auto &q:rows)best=min(best,score(q));L v=L(cl(Z(n+1)*mean,3*m))+score(common)+best;
  mx=max(mx,abs(v));for(int p=0;p<P;p++){Z y=j+1+L(m)*g*p;
    // Each product is in signed 128 bits under the guards, for |v|<=128*mean/m.
    if(abs(v)>128*mean/m)throw runtime_error("scale guard");
    sum+=cl(Z(v)*(scale/mean)*m*m*m,8*y*y*y);}
 }
 // All finite covariance trials have magnitude <16 by the coefficient l1 norm.
 for(auto &q:rows)if( (n+1)/3.+(q.pad+common.pad)/6. >=128.)throw runtime_error("tail norm");
 Z var=cl(16*scale,Z(m)*X*X*X),end=Z(X)+g*P,tail=cl(8*scale,end*end);
 cout<<"{\"scale\":\""<<show(scale)<<"\",\"weighted\":\""<<show(sum)<<"\",\"variation\":\""<<show(var)<<"\",\"tail\":\""<<show(tail)<<"\",\"total\":\""<<show(sum+var+tail)<<"\",\"grid\":"<<g<<",\"X\":"<<X<<",\"mesh\":"<<m<<",\"periods\":"<<P<<",\"choices\":"<<rows.size()<<",\"frequencies\":"<<freq.size()<<"}\n";
}
