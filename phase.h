#pragma once
#include "faces.h"
#include "clock.h"
constexpr double level=.50000000001;
struct Phase{
    const Circuit& c;
    int k;
    B r;
    bool project(B& x,B& y)const{
        // (1-r)(x-level) = r(level-y)
        auto cut=[](B& a,B b){
            if(a.hi<b.lo||b.hi<a.lo)return false;
            a=meet(a,b);return true;
        };
        if(r.hi<1&&!cut(x,level+(r/(1-r))*(level-y)))return false;
        if(r.lo>0&&!cut(y,level-((1-r)/r)*(x-level)))return false;
        return true;
    }
    void shrink(Band& z)const{
        require(project(z.x[k],z.x[k+1]),"lost phase");
    }
};
struct Speed{
    B dt,v,w;
};
struct Sector{
    const Field& f;
    const Phase& s;
    Speed whole;
    Piece* tape;
    Speed slope(B x,B y,int face=0,B bound=0)const{
        int k=s.k;
        B p=f.t.x[k-1],q=f.t.x[k+2];
        if(face==k-1&&face)p=bound;
        if(face==k+2)q=bound;
        Link e=f.c.pair(k,p,x,f.t.s[k]),g=f.c.pair(k+1,x,y,f.t.s[k+1]),h=f.c.pair(k+2,y,q,f.t.s[k+2]);
        Message u=f.u[k-1],v=f.v[k+2];
        if(k>1)u=Field::fromLeft(f.u[k-2],face==k-1?f.c.pair(k-1,f.t.x[k-2],p,f.t.s[k-1]):f.e[k-1],e);
        if(k+2<=f.c.n)v=Field::fromRight(f.v[k+3],h,face==k+2?f.c.pair(k+3,q,f.t.x[k+3],f.t.s[k+3]):f.e[k+3]);
        auto a=Field::fromLeft(u,e,g),b=Field::fromRight(v,g,h);
        B diff=x-y;
        B det=1-a.k*b.k;
        require(det.lo>0&&diff.lo>0,"section order");
        Speed z{};
        Tile* tile=nullptr;
        if(tape&&!face){
            tile=&tape->tiles.emplace_back();
            tile->distance=diff;tile->x=x;tile->y=y;
            auto tighten=[&](B v){
                if(v.lo<=tile->distance.hi&&v.hi>=tile->distance.lo)
                    tile->distance=meet(tile->distance,v);
            };
            if(s.r.lo>0)tighten((x-level)/s.r);
            if(s.r.hi<1)tighten((level-y)/(1-s.r));
        }
        for(int j=0;j<8;j++){
            B pp=endp(a.p,j&1),qq=endp(b.p,j&2),r=endp(s.r,j&4);
            B U=pp-a.k*qq,V=qq-b.k*pp;
            B den=(1-r)*U+r*V;
            require(den.lo>0,"section stall");
            auto append=[&](B& m,B value){m=j?hull(m,value):value;};
            append(z.dt,det/den);
            if(tile)tile->point[j]={det/den,(U-V)/den};
            if(face==k-1&&face)append(z.v,(u.p*det-u.k*U)/den);
            else if(face==k+2)append(z.v,(v.p*det-v.k*V)/den);
            else if(face==k+1)append(z.v,V/den);
            else if(face==k)append(z.v,U/den);
        }
        z.dt=z.dt*diff;z.v=z.v*diff;
        return z;
    }
    Speed tiles(B x,B y,int i=0,B bound=0)const{
        int n=min(24,1+int(max(x.hi-x.lo,y.hi-y.lo)*64));
        Speed z;bool first=true;
        bool useX=(x.hi-x.lo>y.hi-y.lo);
        B a=useX?x:y;
        double l=a.lo;
        for(int j=1;j<=n;j++){
            double r=j==n?a.hi:a.lo+(a.hi-a.lo)*j/n;
            B p=useX?B(l,r):x,q=useX?y:B(l,r);l=r;
            if(!s.project(p,q))continue;
            auto v=slope(p,q,i,bound);
            if(first)z=v;
            else z.dt=hull(z.dt,v.dt),z.v=hull(z.v,v.v);
            first=false;
        }
        if(first){require(i>0,"no sector");return {};}
        return z;
    }
    Sector(const Field& f,const Phase& s,Piece* piece=nullptr):f(f),s(s),tape(piece){
        whole=tiles(f.t.x[s.k],f.t.x[s.k+1]);
        if(tape)tape->basic=whole.dt;
    }
    B face(int i,B bound)const{
        int k=s.k;
        if(i<k-1||i>k+2)return f.face(i,bound,false)*whole.dt;
        B x=f.t.x[k],y=f.t.x[k+1];
        if(i==k)x=bound;
        if(i==k+1)y=bound;
        if(!s.project(x,y))return 0;
        return tiles(x,y,i,bound).v;
    }
};
