#pragma once
#include "atlas.h"
#ifdef HALF_CELLS
#include <memory>
// Subdivide each original voltage cell into four equal subcells on demand.
// The separate global dominance audit still covers the original rectangles.
constexpr int split=2;
#else
constexpr int split=1;
#endif
constexpr int AG=G*split,AX=X0*split,AY=Y0*split,AN=Grid::N*split,AM=Grid::M*split;
inline int indexX(double x){return int(floor(x*AG))-AX;}
inline int indexG(double x){return int(floor(x*AG))-AY;}
#ifdef HALF_CELLS
inline int built=0;
inline const Cell& lookup(int k,int i,int j){
    static Device dev[2]={Device(true),Device(false)};
    static std::vector<std::unique_ptr<Cell>> table(2*AN*AM);
    auto& p=table[(k*AN+i)*AM+j];
    if(!p){
        if(!(built++%64))guard();
        B x((i+AX)*1./AG,(i+AX+1)*1./AG),g((j+AY)*1./AG,(j+AY+1)*1./AG);
        auto a=at(dev[k],x,g,x.hi<=0);
        p=std::make_unique<Cell>();Cell& z=*p;
        z.qd=a.q.c;z.qg=a.qg.c;z.fc=a.core.c+a.rest;z.fx=a.core.x;z.fg=a.core.g;
        z.t={a.q.x,-a.q.g,a.qg.g,-a.qg.x,meet(a.core.v+a.rest,z.cur(sym(.5/AG),sym(.5/AG))),a.fg};
    }
    return *p;
}
inline Tab query(int k,B x,B g){
    int a=indexX(x.lo),b=indexX(x.hi),c=indexG(g.lo),d=indexG(g.hi);
    if(x.lo==0)--a;
    require(a>=0&&b<AN&&c>=0&&d<AM,"subgrid");
    Tab t;
    for(int i=a;i<=b;i++)for(int j=c;j<=d;j++){
        const Cell& z=lookup(k,i,j);Tab u=z.t;
        if(i==a||i==b||j==c||j==d){
            B dx=meet(x-(i+AX+.5)/AG,sym(.5/AG));
            B dg=meet(g-(j+AY+.5)/AG,sym(.5/AG));
            u.f=meet(u.f,z.cur(dx,dg));
        }
        if(i==a&&j==c)t=u;else t.add(u);
    }
    return t;
}
#else
inline const Cell& lookup(int k,int i,int j){return grid[k].t[i*Grid::M+j];}
inline Tab query(int k,B x,B g){return grid[k].get(x,g);}
#endif
