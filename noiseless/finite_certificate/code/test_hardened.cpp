// A synthetic boundary-state regression; not an actual n=5 search state.
#define main archived_search_main
#include "search5_hardened.cpp"
#undef main
int main(){
 BS satisfied{};
 bool ok=dfs(U(0),(1u<<25)-1,0,1,satisfied);
 if(!ok||nodes!=1||leaves!=1||!selected.empty())return 1;
 std::cout<<"PASS: satisfied empty-candidate state with one remaining query\n";
 return 0;
}
