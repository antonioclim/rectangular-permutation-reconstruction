#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <vector>
#include <set>
#include <stdexcept>
using U=__uint128_t;
int pc(U x){return __builtin_popcountll((uint64_t)x)+__builtin_popcountll((uint64_t)(x>>64));}
int first(U x){return (uint64_t)x?__builtin_ctzll((uint64_t)x):64+__builtin_ctzll((uint64_t)(x>>64));}
U bit(int i){return (U)1<<i;}
constexpr int W=95;
using BS=std::array<uint64_t,W>;
std::vector<U> masks;std::array<BS,100> hits{};std::array<uint32_t,100> corners;std::array<U,25> bycell{};std::array<uint32_t,5> rows{},cols{};std::vector<int> selected;uint64_t nodes=0,dead=0,cut=0,leaves=0;uint64_t nd[10]{};int target=9;
// Exact branching on an unsatisfied separation condition, partitioning its available choices.
bool dfs(U available,uint32_t cov,uint32_t priv,int rem,const BS& unsat){
 ++nodes; ++nd[rem];
 // A satisfied instance succeeds even if no unused candidate remains.
 if(std::all_of(unsat.begin(),unsat.end(),[](uint64_t x){return x==0;})){++leaves;return true;}
 if(nodes%10000000==0)std::cerr<<"progress "<<nodes<<" rem "<<rem<<std::endl;
 int uncovered=25-__builtin_popcount(cov);if(uncovered>4*rem){++cut;return false;}
 int er=0,ec=0;for(int i=0;i<5;i++){er+=(__builtin_popcount(rows[i]&~cov)+1)/2;ec+=(__builtin_popcount(cols[i]&~cov)+1)/2;}if(er>2*rem||ec>2*rem){++cut;return false;}
 // independent: no private-corner pruning
 U best=0;int bestcnt=101;U inter=available,used=0;int packing=0;
 for(int j=0;j<W;j++){uint64_t x=unsat[j];while(x){int i=64*j+__builtin_ctzll(x);x&=x-1;U a=masks[i]&available;if(!a){++dead;return false;}if(rem==1){inter&=a;if(!inter){++dead;return false;}}else{if(!(a&used)){used|=a;if(++packing>rem){++cut;return false;}}int c=pc(a);if(c<bestcnt){bestcnt=c;best=a;}}}}
 if(rem==1){if(!inter){++dead;return false;}selected.push_back(first(inter));++leaves;return true;}
 if(bestcnt==101){++leaves;return true;}
 if(!rem){++dead;return false;}
 // Choose most new cells first; ties by candidate index.
 std::vector<int> choices;while(best){int i=first(best);best^=bit(i);choices.push_back(i);}
 std::sort(choices.begin(),choices.end(),[&](int a,int b){int x=__builtin_popcount(corners[a]&~cov),y=__builtin_popcount(corners[b]&~cov);return x!=y?x>y:a<b;});
 for(int i:choices){U v=bit(i);available&=~v;selected.push_back(i);BS next;for(int j=0;j<W;j++)next[j]=unsat[j]&~hits[i][j];if(dfs(available,cov|corners[i],(priv&~corners[i])|(corners[i]&~cov),rem-1,next))return true;selected.pop_back();}
 return false;
}
int main(int argc,char**argv){if(argc!=3){std::cerr<<"usage: search constraints root\n";return 2;}std::ifstream f(argv[1]);int n;if(!(f>>n)||n!=6040){std::cerr<<"invalid header\n";return 2;}BS full{};std::set<U> distinct;for(int i=0;i<n;i++){uint64_t a,b;if(!(f>>a>>b)||b>=(1ull<<36)||(a==0&&b==0)){std::cerr<<"invalid mask\n";return 2;}U mask=(U)b<<64|a;if(!distinct.insert(mask).second){std::cerr<<"duplicate mask\n";return 2;}masks.push_back(mask);full[i/64]|=1ull<<(i%64);U x=masks.back();while(x){int k=first(x);x^=bit(k);hits[k][i/64]|=1ull<<(i%64);}}std::string trailing;if(f>>trailing){std::cerr<<"trailing input\n";return 2;}int t=0;for(int a=0;a<5;a++)for(int b=a+1;b<5;b++)for(int c=0;c<5;c++)for(int d=c+1;d<5;d++){uint32_t p=(1u<<(5*a+c))|(1u<<(5*a+d))|(1u<<(5*b+c))|(1u<<(5*b+d));corners[t]=p;for(int j=0;j<25;j++)if(p>>j&1)bycell[j]|=bit(t);t++;}
 for(int i=0;i<5;i++)for(int j=0;j<5;j++){rows[i]|=1u<<(5*i+j);cols[i]|=1u<<(5*j+i);}
 assert(t==100);U A=(bit(100)-1);int reps[]={0,1,11}; // (0,1)*(0,1),(0,1)*(0,2),(0,2)*(0,2)
 int wanted=std::stoi(argv[2]);if(wanted!=0&&wanted!=1&&wanted!=11){std::cerr<<"invalid root\n";return 2;}
 for(int i:reps){if(i!=wanted)continue;selected={i};uint64_t before=nodes;BS b;for(int j=0;j<W;j++)b[j]=full[j]&~hits[i][j];bool found=dfs(A^bit(i),corners[i],corners[i],target-1,b);std::cout<<"root="<<i<<" found="<<found<<" nodes="<<nodes-before<<" total="<<nodes<<" prunes="<<cut<<" dead="<<dead<<" solutions="<<leaves<<std::endl;if(found){for(int j:selected)std::cout<<j<<" ";std::cout<<std::endl;return 1;}}std::cout<<"COMPLETE_NO_WITNESS"<<std::endl;for(int i=0;i<10;i++)std::cout<<nd[i]<<" ";std::cout<<std::endl;
 return 0;
}
