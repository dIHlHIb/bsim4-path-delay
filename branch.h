#pragma once
#include "subgrid.h"
#include "constants.h"
struct Link{B a,l,b,r,f,h; B u,d,e;};
inline B branchRail(){return sym(.0012);}
inline Link oneLink(int k,B p,B x,B y,B w,B other){
    // y is the signed distance of the internal source from its ideal rail.
    require(y.lo>-.148&&y.hi<.148,"stack box");
    B delta=sym(2e-12);
    B drop=1-x-y,gate=p-y+w;
    require(drop.lo>-.148&&drop.hi<1.148&&gate.lo>-.179&&gate.hi<1.179,"stack domain");
    auto d=query(k,1-x-y+delta,p-y+w);
    auto o=query(1-k,x+delta,1-p+other);
    auto t=query(1-k,x+delta,other);
    auto r=query(k,y+delta,1+w);
    B a=d.a-d.l,b=d.r-d.b;
    B pivot=1+a-b+fingers*r.a;
    require(pivot.lo>0,"stack pivot");
    B D=(d.a-d.r)/pivot,E=(d.l-d.b)/pivot;
    B bottom=fingers*r.f-d.j;
    B F=(1-a/pivot)*d.f-o.f-t.f+(a/pivot)*bottom;
    B H=o.j-d.j-(b/pivot)*(d.f-bottom);
    return {d.a+o.a+t.a-a*D,d.l+o.l-a*E,d.b+o.b-b*E,d.r+o.r-b*D,
            F,H,(d.f-bottom)/pivot,D,E};
}
// Full unreduced charge law, dominance contributions of the isolated-well
// transistor, including absolute values on both off-diagonals.
inline void branchMargins(){
    for(auto &g:grid){
        double l=100,r=100,s=100;
        for(auto& z:g.t){
            auto& u=z.t;
            require(u.a.lo>u.l.mag()&&u.b.lo>u.r.mag(),"individual dominance");
            l=min(l,2*min(0.,u.l.lo));
            r=min(r,2*min(0.,u.r.lo));
            s=min(s,(B(2)*(min(0.,(u.a-u.r).lo)+B(min(0.,(u.b-u.l).lo)))).lo);
        }
        printf("branch margins %.9g %.9g %.9g\n",l,r,s);
        require(l>-.25&&r>-.25&&s>-2,"branch dominance");
        // At least .5 fF for output rows. For the source use the
        // minimum diagonal of each bottom unit as well.
        for(auto& z:g.t)require((1+B(s)+fingers*z.t.a).lo>.25,"source dominance");
    }
}
inline Link stackLink(int k,B p,B x,B y,B w,B other){
    int count=min(3,1+int((y.hi-y.lo)*105));
    if(count==1)return oneLink(k,p,x,y,w,other);
    Link r;double left=y.lo;
    for(int j=1;j<=count;j++){
        double right=j==count?y.hi:y.lo+(y.hi-y.lo)*j/count;
        auto v=oneLink(k,p,x,B(left,right),w,other);left=right;
        if(j==1)r=v;
        else{
            r.a=hull(r.a,v.a);r.l=hull(r.l,v.l);r.b=hull(r.b,v.b);
            r.r=hull(r.r,v.r);r.f=hull(r.f,v.f);r.h=hull(r.h,v.h);
            r.u=hull(r.u,v.u);r.d=hull(r.d,v.d);r.e=hull(r.e,v.e);
        }
    }
    return r;
}
