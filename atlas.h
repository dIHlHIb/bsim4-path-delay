#pragma once
#include "device.h"
#include "guard.h"
#include <vector>
#include <string>
constexpr int G=256,X0=-38,X1=G-X0,Y0=-46,Y1=G-Y0;
constexpr double RAIL= -X0*1./G;
struct Tab {
    B a,l,b,r,f,j; // Qdx, -Qdg, Qgg, -Qgx, Id, Ig
    void add(const Tab& t){
        a=hull(a,t.a);l=hull(l,t.l);b=hull(b,t.b);r=hull(r,t.r);f=hull(f,t.f);j=hull(j,t.j);
    }
};
struct Cell{
    Tab t;
    B fc,fx,fg,qd,qg;
    B cur(B u,B v)const{return fc+fx*u+fg*v;}
};
struct Grid{
    static constexpr int N=X1-X0,M=Y1-Y0,H=8;
    std::vector<Cell> t;
    Tab blocks[(N+H-1)/H][(M+H-1)/H];
    double md=1e6,mg=1e6;
    Grid():t(N*M){}
    void generate(int type){
        Device c(type==0);
        Tab all;
        for(int i=0;i<N;i++){
            guard();
            for(int j=0;j<M;j++){
                B x((i+X0)*1./G,(i+X0+1)*1./G),g((j+Y0)*1./G,(j+Y0+1)*1./G);
                Cell &z=t[i*M+j];
                try{
                    Result a=at(c,x,g,x.hi<=0);
                    z.qd=a.q.c;z.qg=a.qg.c;z.fc=a.core.c+a.rest;z.fx=a.core.x;z.fg=a.core.g;
                    z.t={a.q.x,-a.q.g,a.qg.g,-a.qg.x,meet(a.core.v+a.rest,z.cur(sym(.5/G),sym(.5/G))),a.fg};
                }catch(std::exception&e){
                    fprintf(stderr,"cell %d %g %g: %s\n",type,x.lo,g.lo,e.what());throw;
                }
                const auto& b=z.t;
                if(!i&&!j)all=b;else all.add(b);
                md=min(md,down(b.a.lo-b.l.mag()));mg=min(mg,down(b.b.lo-b.r.mag()));
            }
        }

        printf("%c  drain margin %.8g gate margin %.8g\n",type?'p':'n',md,mg);
        for(B a:{all.a,all.l,all.b,all.r,all.f,all.j})printf(" [%.6g,%.6g]",a.lo,a.hi);
        puts("");fflush(stdout);
    }
    void index(){
        for(int i=0;i<N;i++)for(int j=0;j<M;j++){
            Tab& b=blocks[i/H][j/H];auto& a=t[i*M+j].t;
            if(i%H==0&&j%H==0)b=a;else b.add(a);
        }
    }
    Tab get(B x,B g)const{
        int a=int(std::floor(x.lo*G))-X0,b=int(std::floor(x.hi*G))-X0;
        int c=int(std::floor(g.lo*G))-Y0,d=int(std::floor(g.hi*G))-Y0;
        if(!(a>=0&&b<N&&c>=0&&d<M)){
            fprintf(stderr,"atlas miss x %g %g g %g %g\n",x.lo,x.hi,g.lo,g.hi);
            throw std::runtime_error("atlas miss");
        }
        Tab r{};bool first=true;
        // Include both cells on rail equality, where Q has two one-sided slopes.
        if(x.lo==0)a--; 
        for(int i=a;i<=b;){
            bool block=(i%H==0&&i+H-1<=b&&c/H+1<=d/H);
            for(int k=0;k<(block?H:1);k++){
                for(int j=c;j<=d;){
                    if(block&&j%H==0&&j+H-1<=d){
                        if(!k){
                            auto& h=blocks[i/H][j/H];
                            if(first)r=h;else r.add(h);
                            first=false;
                        }
                        j+=H;continue;
                    }
                    const auto& h=t[(i+k)*M+j];
                    Tab u=h.t;
                    if(i+k==a||i+k==b||j==c||j==d){
                        double p=(i+k+X0+.5)/G,q=(j+Y0+.5)/G;
                        B dx=meet(x-B(p),sym(.5/G)),dg=meet(g-B(q),sym(.5/G));
                        u.f=meet(u.f,h.cur(dx,dg));
                    }
                    if(first)r=u;else r.add(u);
                    first=false;++j;
                }
            }
            i+=block?H:1;
        }
        return r;
    }
};
Grid grid[2];
void generate(){
    for(int i:{0,1})grid[i].generate(i);
    B md=1+B(grid[0].md)+grid[1].md;
    B mg=B(grid[0].mg)+grid[1].mg;
    printf("dominance >= %.12f\n",md.lo+min(0.,mg.lo));fflush(stdout);
    require((md+min(0.,mg.lo)).lo>0.25,"charge dominance");
    for(auto& z:grid)z.index();
}
