#include "phase.h"
#include "dc.h"
#include "potential.h"
#include <sstream>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <cstring>
long faces,slabs;
double margin;
void certify(const char* file){
    std::ifstream in(file,std::ios::binary);
    char h[100];
    std::string k;
    require(bool(in.getline(h,sizeof h))&&in.gcount()==long(strlen(h)+1),"header");
    Circuit c{};
    std::istringstream ss(h);
    require(bool(ss>>k>>c.n>>c.mv>>c.m>>c.sections)&&ss.eof(),"format");
    c.mixed=k.rfind("MIX",0)==0;
    c.corner=k.back()=='F'?1:k.back()=='S'?-1:0;
    require(k==c.kind(),"unknown topology or offsets");
    int n=c.n,m=c.m;
    require(!c.mixed||n>=8,"mixed size");
    require((n==1||n==3||n==8||n==16||n==32)&&(c.mv==10||c.mv==30)&&m>0&&m<=1024&&(n==1||(c.sections>=32&&c.sections<=2048&&c.sections%8==0)),"circuit");
    auto read=[&](){
        double a[2];require(bool(in.read((char*)a,sizeof a))&&a[0]>-2&&a[1]<2,"control");
        return B(a[0],a[1]);
    };
    std::clock_t cpu=std::clock();auto start=Clock::now();margin=100;faces=slabs=0;
    int early=0,late=0;
    Band state=c.start(); History all;
    {

        int prefix=-1;
        Restart hit;
        
        for(int j=0;;j++){
            if(!(j%16))guard();
            require(j<22*m,"duration");
            int step=j;
            Band end{};
            end.x[0]=c.input(step+1);
            for(int l=1;l<=n;l++){
                end.x[l]=read();
                if(c.paired(l))end.y[l]=read();
                if(c.stack(l))end.s[l]=read();
            }
            Band tube=c.slab(state,end);
            all.ramp.push_back(tube);
            Field K(c,tube,step);slabs++;
            for(int l=1;l<=n;l++)for(int w=0;w<=int(c.paired(l))+c.stack(l);w++)for(int side:{0,1}){
                B a=endp(w==2?state.s[l]:w?state.y[l]:state.x[l],side),b=endp(w==2?end.s[l]:w?end.y[l]:end.x[l],side);
                B v=w==2?K.internal(l,hull(a,b)):K.face(l,hull(a,b),w);
                B rate=(b-a)*m,slack=side?rate-v:v-rate;
                require(slack.lo>0,"outgoing face");
                margin=min(margin,slack.lo);faces++;
            }
            c.project(end);
            if(n>1){
                require(tube.x[n].hi<.5-1e-11,"prefix");
                B x=tube.x[1],y=tube.x[2];
                if(Phase{c,1,.375}.project(x,y)){
                    tube.x[1]=x;tube.x[2]=y;
                    if(!hit.count++)hit.first=j,hit.z=tube;
                    else hit.z=c.slab(hit.z,tube);
                    hit.last=j+1;
                }
                if((.625*end.x[1]+.375*end.x[2]).lo>level){
                    require(hit.count&&hit.first>=10*m,"input still active");
                    early+=hit.first;late+=hit.last;state=hit.z;
                    break;
                }
            }else{
                if(prefix<0&&tube.x[n].hi>=.5-1e-11)prefix=j;
                if(end.x[n].lo>.5+1e-11){
                    require(prefix>=0,"crossing");
                    early+=prefix;late+=j+1;
                    break;
                }
            }
            state=end;
        }
    }
#ifdef LEAN_CLOCKS
    printf("START %d %d\n",int(early),int(late));
#endif
    B delay=B(early,late)/m-5;
    double lower=delay.lo;
    all.early=early;double lateLoss=0;
    if(n>1){
        int M=int(c.sections);
        for(int i=1;i<=n;i++)state.y[i]=B(-2,2);
        bool crossed=false,possible=false;
        for(int k=1;k<n;k++){
          Span range(n,k,c.mixed);range.shift(state,n,k);
          Timing time;
          time.init=state.x[k]-state.x[k+1];
          for(int j=(k==1?3*M/8:0);j<M;j++){
            if(!(j%8))guard();
            Band end=state;
            for(int l=range.lo;l<=range.hi;l++){end.x[l]=read();if(c.stack(l))end.s[l]=read();}
            Phase s{c,k,B(j,j+1)/M};
            Band tube=c.slab(state,end,range.lo-1,range.hi+1);
            s.shrink(tube);
            Field K(c,tube,10*m,k);
            Sector sec(K,s,&time.steps.emplace_back());
            ++slabs;
            all.frames.push_back({tube,k,j,sec.whole.dt/M});
            for(auto& tile:time.steps.back().tiles)
                all.frames.back().patches.push_back({tile.x,tile.y,tile.rate(0,0)/M});
            if(k==n-1){
                B dist=tube.x[k]-tube.x[k+1]; require(dist.lo>0,"end order");
                if((level-(1-s.r)*dist).hi>=.5-1e-11)possible=true;
                if(possible)
                    lateLoss=up(lateLoss+all.frames.back().dt.hi);
            }
            for(int l=range.lo;l<=range.hi;l++)for(int u=0;u<=int(c.stack(l));u++)for(int side:{0,1}){
                B a=endp(u?state.s[l]:state.x[l],side),b=endp(u?end.s[l]:end.x[l],side);
                B v=u?K.internal(l,hull(a,b))*sec.whole.dt:sec.face(l,hull(a,b)),rate=(b-a)*M;
                B slack=side?rate-v:v-rate;
                require(slack.lo>0,"phase face");
                margin=min(margin,slack.lo);faces++;
            }
            if(range.hi>=n&&tube.x[n].hi>=.5-1e-11)crossed=true;
            if(!crossed)time.prefix++;
            Phase{c,k,B(j+1)/M}.shrink(end);
            state=end;
          }
          require(k==n-1||!crossed,"premature hit");
          const B window=time.range(M);
#ifdef LEAN_CLOCKS
          printf("WINDOW %d %a %a\n",k,window.lo,window.hi);
#endif
          delay=delay+window;
          lower=delay.lo;
        }
        require(crossed&&state.x[n].lo>.5+2e-12,"terminal");
        all.terminal=state;
        printf("classic %.9f %.9f loss %.8f\n",delay.lo,delay.hi,lateLoss);fflush(stdout);
        const B potential=all.run(c);
#ifdef LEAN_CLOCKS
        printf("POTENTIAL %a %a %a\n",potential.lo,potential.hi,lateLoss);
#endif
        delay=meet(delay,potential-5-B(0,lateLoss));
        lower=delay.lo;
    }
    require(in.peek()==EOF&&in.eof()&&!in.bad(),"trailing data");
    printf("circuit %s %s\n",c.mixed?"mixed":"inverter",c.kind());
    printf("PASS %d %d %d %d %.17g %.17g %ld %ld %.8g %.6f %.6f %s %s\n",
           n,c.mv,m,c.sections,lower,delay.hi,slabs,faces,margin,elapsed(start),
           (std::clock()-cpu)*1./CLOCKS_PER_SEC,c.kind(),file);
    fflush(stdout);
}
int main(int argc,char**argv){
  try{
    guard();auto t=Clock::now();auto cpu=std::clock();
    require(argc>1,"file required");
    generate();dc();rails();branchMargins();branchDC();rails(true);
    printf("setup %.6f s %.6f cpu\n",elapsed(t),(std::clock()-cpu)*1./CLOCKS_PER_SEC);fflush(stdout);
    int failures=0;
    for(int i=1;i<argc;i++){
        try{certify(argv[i]);}
        catch(const std::exception& e){
            printf("FAILED %s %s\n",argv[i],e.what());++failures;
        }
        fflush(stdout);
    }
    struct rusage usage;getrusage(RUSAGE_SELF,&usage);
    printf("peak RSS %ld bytes\n",usage.ru_maxrss);return failures?1:0;
  }catch(const std::exception& e){fprintf(stderr,"REFUSED %s\n",e.what());return 1;}
}
