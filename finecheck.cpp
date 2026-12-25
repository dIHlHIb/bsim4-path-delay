#define HALF_CELLS
#define main replay
#include "check.cpp"
#undef main
int main(int argc,char**argv){
    int code=replay(argc,argv);
    if(!code)printf("verified %d subcells\n",built);
    return code;
}
