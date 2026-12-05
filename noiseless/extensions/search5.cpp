#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <vector>
using U=__uint128_t;
int pc(U x){return __builtin_popcountll((uint64_t)x)+__builtin_popcountll((uint64_t)(x>>64));}
int first(U x){return (uint64_t)x?__builtin_ctzll((uint64_t)x):64+__builtin_ctzll((uint64_t)(x>>64));}
U bit(int i){return (U)1<<i;}
std::vector<U> masks;std::array<uint32_t,100> corners;std::array<U,25> bycell{};std::vector<int> selected;uint64_t nodes=0,dead=0,cut=0,leaves=0;uint32_t covered=0,privatebits=0;int target=9;
// Exact branching on an unsatisfied separation condition, partitioning its available choices.
bool dfs(U S,U available,uint32_t cov,uint32_t priv,int rem){
 ++nodes;
 int uncovered=25-__builtin_popcount(cov);if(uncovered>4*rem){++cut;return false;}
 int excess=0;for(int i:selected){int p=__builtin_popcount(corners[i]&priv);excess+=std::max(0,p-2);}if(uncovered+excess>4*rem){++cut;return false;}
 // Every currently uncovered cell must have an available query.
 U best=0;int bestcnt=101;
 for(int i=0;i<25;i++)if(!(cov>>i&1)){U a=available&bycell[i];int c=pc(a);if(!c){++dead;return false;}if(c<bestcnt){bestcnt=c;best=a;}}
 // Look at smallest separation sets first; need not scan all when uncovered cell exists.
 if(!best || bestcnt>3){for(auto x:masks){if(x&S)continue;U a=x&available;int c=pc(a);if(c<bestcnt){bestcnt=c;best=a;if(c<=1)break;}}}
 if(bestcnt==101){++leaves;return true;}
 if(!best||!rem){++dead;return false;}
 if(uncovered+excess==4*rem){ // all future incidences must be on uncovered or private excess; no already nonprivate cell.
   U tmp=best;while(tmp){int i=first(tmp);tmp^=bit(i);if(corners[i]&(cov&~priv))best^=bit(i);}
 }
 // Choose most new cells first; ties by candidate index.
 std::vector<int> choices;while(best){int i=first(best);best^=bit(i);choices.push_back(i);}
 std::sort(choices.begin(),choices.end(),[&](int a,int b){int x=__builtin_popcount(corners[a]&~cov),y=__builtin_popcount(corners[b]&~cov);return x!=y?x>y:a<b;});
 for(int i:choices){U v=bit(i);available&=~v;selected.push_back(i);if(dfs(S|v,available,cov|corners[i],(priv&~corners[i])|(corners[i]&~cov),rem-1))return true;selected.pop_back();}
 return false;
}
int main(int argc,char**argv){std::ifstream f(argv[1]);int n;f>>n;for(int i=0;i<n;i++){uint64_t a,b;f>>a>>b;masks.push_back((U)b<<64|a);}int t=0;for(int a=0;a<5;a++)for(int b=a+1;b<5;b++)for(int c=0;c<5;c++)for(int d=c+1;d<5;d++){uint32_t p=(1u<<(5*a+c))|(1u<<(5*a+d))|(1u<<(5*b+c))|(1u<<(5*b+d));corners[t]=p;for(int j=0;j<25;j++)if(p>>j&1)bycell[j]|=bit(t);t++;}
 assert(t==100);U A=(bit(100)-1);int reps[]={0,1,11}; // (0,1)*(0,1),(0,1)*(0,2),(0,2)*(0,2)
 for(int i:reps){selected={i};uint64_t before=nodes;bool found=dfs(bit(i),A^bit(i),corners[i],corners[i],target-1);std::cout<<"root="<<i<<" found="<<found<<" nodes="<<nodes-before<<" total="<<nodes<<" prunes="<<cut<<" dead="<<dead<<" solutions="<<leaves<<std::endl;if(found){for(int j:selected)std::cout<<j<<" ";std::cout<<std::endl;return 0;}}std::cout<<"COMPLETE_NO_WITNESS"<<std::endl;
}
