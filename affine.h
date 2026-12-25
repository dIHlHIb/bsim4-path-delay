#pragma once
#include "phase.h"
// Affine model y = c + x * (drop - x0) + g * (gate - g0) on a query.
// c encloses the complete nonlinear remainder (including constant).
struct Model{B c; double x,g;};
struct Approx{Model f,d,h;B leak;};
inline const Cell &point(int k,double x,double g){
    int i=indexX(x),j=indexG(g);
    require(0<=i&&i<AN&&0<=j&&j<AM,"point");
    return lookup(k,i,j);
}
inline Approx approx(int k,B x,B g,double x0,double g0){
    int a=indexX(x.lo),b=indexX(x.hi),c=indexG(g.lo),d=indexG(g.hi);
    if(x.lo==0)--a;
    require(0<=a&&b<AN&&0<=c&&d<AM,"affine grid");
    auto& center=point(k,x0,g0);
    Approx w{{{},center.fx.mid(),center.fg.mid()},{{},center.t.a.mid(),-center.t.l.mid()},{{},-center.t.r.mid(),center.t.b.mid()}};
    for(int i=a;i<=b;i++){
        double u=(i+AX+.5)/AG;B X=B(u)-x0,dx=meet(x-u,sym(.5/AG));
        for(int j=c;j<=d;j++){
            double v=(j+AY+.5)/AG;B Y=B(v)-g0,dg=meet(g-v,sym(.5/AG));
            const Cell& z=lookup(k,i,j);
            bool first=i==a&&j==c;
            auto add=[&](Model& m,B t,B sx,B sg){
                B val=t-m.x*X-m.g*Y+(sx-m.x)*dx+(sg-m.g)*dg;
                m.c=first?val:hull(m.c,val);
            };
            add(w.f,z.fc,z.fx,z.fg);add(w.d,z.qd,z.t.a,-z.t.l);
            add(w.h,z.qg,-z.t.r,z.t.b);
            w.leak=first?z.t.j:hull(w.leak,z.t.j);
        }
    }
    return w;
}
using Real=std::array<double,L>;
struct Jets{
    Vec x; Real mid; int lo,hi,n;
    Approx dev[L][2];
    B W;
    // Fit charge rows at the progress midpoint. Padded currents see their
    // own extra 2e-12 on both coordinates in addition to the affine model.
    Jets(const Circuit& c,const Band& state,int l,int h):x(state.x),lo(l),hi(h),n(c.n),W(c.corner?B(0):sym(up(c.mv*.001))){
        for(int i=l-1;i<=h;i++)mid[i]=x[i].mid();
        for(int i=l;i<=h;i++)for(int j:{0,1}){
            B bias=c.bias(j);
            B drop=j?x[i]:1-x[i],gate=(j?1-x[i-1]:x[i-1])+W+bias;
            double d0=j?mid[i]:1-mid[i],g0=(j?1-mid[i-1]:mid[i-1])+bias.mid();
            B src=(!j&&c.stack(i))?state.s[i]:B(0);
            drop=drop-src;gate=gate-src;
            auto& z=dev[i][j]=approx(((i-1)&1)^j,drop+sym(2e-12),gate+sym(2e-12),d0,g0);
            B dd=(j?B(mid[i]):1-B(mid[i]))-d0,dg=(j?1-B(mid[i-1]):B(mid[i-1]))+bias-g0;
            for(auto m:{&z.f,&z.d,&z.h})m->c=m->c-(B(m->x)+m->g)*src;
            z.f.c=z.f.c+(dd+sym(2e-12))*z.f.x+(dg+sym(2e-12))*z.f.g;
            for(auto m:{&z.d,&z.h})m->c=m->c+dd*m->x+dg*m->g;
            // The extra parallel device has fixed gate, no gate loading on
            // the previous row, and a separate offset, here ranged locally.
            if(c.stack(i)&&j){
                auto fixed=approx(1-((i-1)&1),x[i]+sym(2e-12),W+bias+sym(2e-12),mid[i],0);
                z.f.c=z.f.c+fixed.f.c+fixed.f.g*(W+bias+sym(2e-12))+fixed.f.x*sym(2e-12);
                z.d.c=z.d.c+fixed.d.c+fixed.d.g*(W+bias);
                for(auto m:{&z.f,&z.d}){
                    B v=B(m->x)+(m==&z.f?fixed.f.x:fixed.d.x);
                    m->x=v.mid();m->c=m->c+(v-m->x)*(x[i]-mid[i]);
                }
            }

        }
    }
};
// Tridiagonal transpose of M + factor * F_x. Only for selecting weights.
struct Fit{
    Real lower{},diag{},upper{},sub{},self{},F{};
    int lo,hi;
    Fit(const Jets& a,int l,int h):lo(l),hi(h){
        for(int i=lo;i<=hi;i++)diag[i]=1;
        for(int i=a.lo;i<=a.hi;i++)for(int j:{0,1}){
            auto& z=a.dev[i][j]; int s=j?-1:1;
            diag[i]+=z.d.x; lower[i]-=z.h.x;
            diag[i-1]+=z.h.g;upper[i-1]-=z.d.g;
            F[i]+=s*z.f.c.mid();F[i-1]-=s*z.leak.mid();
            sub[i-1]+=z.f.g;self[i]-=z.f.x;
        }
    }
    double prod(const Real& a)const{
        double s=0;for(int i=lo;i<=hi;i++)s+=F[i]*a[i];return s;
    }
    Real solve(Real b,double fac)const{
        Real u{};
        for(int i=lo;i<=hi;i++){
            double piv=diag[i]+fac*self[i]-lower[i]*u[i-1];
            u[i]=(upper[i]+fac*sub[i])/piv;
            b[i]=(b[i]-lower[i]*b[i-1])/piv;
        }
        for(int i=hi;i>=lo;i--)b[i]-=u[i]*b[i+1];
        return b;
    }
    Real select(Real tail,int k,double r,double dt,bool last)const{
        Real rhs{},n{};
        if(last)n[hi]=1;
        else{
            if(k){n[k]=1-r;n[k+1]=r;}
            for(int i=lo;i<=hi;i++)
                rhs[i]=lower[i]*tail[i-1]+(diag[i]+.5*dt*self[i])*tail[i]+(upper[i]+.5*dt*sub[i])*tail[i+1];
        }
        auto a=solve(rhs,-.5*dt),z=solve(n,-.5*dt);
        double adjust=(last||k)?(-1-prod(a))/prod(z):0;
        for(int i=lo;i<=hi;i++)a[i]+=adjust*z[i];
        return a;
    }
};
