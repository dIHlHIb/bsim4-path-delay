#pragma once
#include "affine.h"
struct Patch{B x,y,dt;};
struct Frame{
    Band state;
    int k,j;
    B dt;std::vector<Patch> patches;
};
struct Form{
    B c;
    Vec x{},off[2]{};
    void add(const Jets& a,int i,int j,B t,B d,B h,B ig){
        auto& z=a.dev[i][j];
        c=c+t*z.f.c+d*z.d.c+h*z.h.c+ig*z.leak;
        B dx=t*z.f.x+d*z.d.x+h*z.h.x,dg=t*z.f.g+d*z.d.g+h*z.h.g;
        int s=j?-1:1;
        x[i]=x[i]-s*dx;x[i-1]=x[i-1]+s*dg;
        off[j][i]=dg;
    }
    B range(const Jets& a)const{
        B v=c;
        for(int i=a.lo-1;i<=a.hi;i++)v=v+x[i]*(a.x[i]-a.mid[i]);
        return v;
    }
};
inline double wid(B z){return z.hi-z.lo;}
struct ClockBound{
    Vec w[2]{};
    B total{},bands{};
    double unsignedWidth=0,saved=0;
    void accumulate(const Jets& a,Real start,Real end,B dt,const Frame* frame=nullptr){
        Form form;
        Vec dl{},lm{};
        for(int i=0;i<L;i++)if(i<a.lo||i>a.hi||(i==a.hi&&i<a.n))
            require(start[i]==0&&end[i]==0,"potential support");
        B drift=0;
        // Integral on normalized slab s in [0,1]. Keep dt times lambda_mid
        // at each endpoint of the rate range. The remaining centered term
        // integrates to zero for constant rate and constant current.
        for(int i=a.lo;i<=a.hi;i++){
            dl[i]=B(end[i])-start[i];lm[i]=(B(start[i])+end[i])*.5;
            form.x[i]=dl[i];form.c=form.c+dl[i]*a.mid[i];
            for(int j:{0,1}){
                const auto& z=a.dev[i][j];
                int s=j?-1:1;
                form.add(a,i,j,s*lm[i]*dt.mid(),-s*dl[i],s*dl[i-1],-s*lm[i-1]*dt.mid());
                B D=a.x[i]-a.mid[i],P=a.x[i-1]-a.mid[i-1];
                B f=z.f.c+z.f.x*(-s*D)+z.f.g*(s*P+a.W);
                drift=drift+s*(dl[i]*(dt*f-B(dt.mid())*z.f.c.mid())-dl[i-1]*dt*z.leak);
            }
        }
        form.c=form.c+dt.mid();
        B base=form.range(a);
        B shift=0;
        for(int j:{0,1})for(int i=a.lo;i<=a.hi;i++){
            w[j][i]=w[j][i]+form.off[j][i];
            shift=shift+form.off[j][i]*a.W;
        }
        // T could be anywhere between its extrema. Evaluate the remaining
        // affine expression at both endpoints, preserving shared voltages.
        Form correction; correction.c=1;
        for(int i=a.lo;i<=a.hi;i++)for(int j:{0,1}){
            int s=j?-1:1;
            correction.add(a,i,j,s*lm[i],0,0,-s*lm[i-1]);
            correction.c=correction.c+correction.off[j][i]*a.W;
        }
        auto part=[&](double e,const Patch* tile){
            B t=B(e)-dt.mid();
            B v=form.c+t*correction.c;
            for(int i=a.lo-1;i<=a.hi;i++){
                B x=a.x[i];
                if(tile&&i==frame->k)x=tile->x;
                if(tile&&i==frame->k+1)x=tile->y;
                v=v+(form.x[i]+t*correction.x[i])*(x-a.mid[i]);
            }
            return v;
        };
        B val=hull(part(dt.lo,nullptr),part(dt.hi,nullptr));
        if(frame){
            B tiles;bool empty=true;
            for(auto& tile:frame->patches){
                B z=hull(part(tile.dt.lo,&tile),part(tile.dt.hi,&tile));
                tiles=empty?z:hull(tiles,z);empty=false;
            }
            require(!empty,"missing tiles");
            B reduced=meet(val,tiles);
            saved+=wid(val)-wid(reduced);val=reduced;
        }
        val=val+sym(up(.25*drift.mag()));
        bands=bands+base;total=total+val;
        unsignedWidth+=wid(shift);
    }
    B value(B W)const{
        B z=total;
        for(auto& v:w)for(auto a:v)z=z+a*W;
        return z;
    }
};
struct History{
    std::vector<Frame> frames;
    Band terminal{};
    std::vector<Band> ramp;int early=0;
    B run(const Circuit& c){
        int n=c.n,M=c.sections;
        ClockBound acc; Real tail{};
        Jets target(c,terminal,max(1,n-4),n);
        tail=Fit(target,target.lo,n).select({},0,0,0,true);
        acc.accumulate(target,tail,{},0); // minus end
        double endwidth=wid(acc.total);
        for(int idx=int(frames.size())-1;idx>=0;idx--){
            if(idx%6==0)guard();
            auto &e=frames[idx];int k=e.k;
            int l=max(1,k-3),h=min(n,k+4);
            Jets a(c,e.state,l,min(n,h+2));
            auto start=Fit(a,l,h).select(tail,k,(e.j+.5)/M,e.dt.mid(),false);
            acc.accumulate(a,start,tail,e.dt,&e);tail=start;
            if(e.j==0||idx==0) {
                printf("back %2d base %.5f remainder %.5f affine %.5f gross %.5f\n",k,wid(acc.bands),wid(acc.total),wid(acc.value(a.W))-wid(acc.total),acc.unsignedWidth);
                fflush(stdout);
            }
        }
        auto prev=wid(acc.total);
        for(int j=int(ramp.size())-1;j>=0;j--){
            if(j%10==0)guard();
            Jets a(c,ramp[j],1,min(n,6));
            bool hit=j>=early;
            B dt=hit?B(0,inv(c.m).hi):inv(c.m);
            Real start=hit?tail:Fit(a,1,min(n,5)).select(tail,0,0,dt.mid(),false);
            acc.accumulate(a,start,tail,dt);tail=start;
        }
        Jets first(c,c.start(),1,min(n,6));acc.accumulate(first,{},tail,0);
        B r=acc.value(first.W);
        printf("tile savings %.8f\n",acc.saved);
        printf("potential start %.6f end %.6f residual %.6f unsigned %.6f fixed %.6f duration %.8f %.8f\n",wid(acc.total)-prev,endwidth,wid(acc.total),acc.unsignedWidth,wid(r)-wid(acc.total),r.lo,r.hi);
        return r;
    }
};
