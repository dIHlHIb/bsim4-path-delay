#pragma once
#include "path.h"
// For rows beyond the active section, both adjacent messages are in
// [-P,P] - [0,K] v. Prove this by induction in either direction.
struct Message{B p,k;};
constexpr double Kmax=.45;
inline double Pmax(int high){return high?.025:.0085;}
inline Message reserve(int high){return {sym(Pmax(high)),B(0,Kmax)};}
inline bool fits(Message h,int high){return h.p.mag()<=Pmax(high)&&h.k.lo>=0&&h.k.hi<=Kmax;}
inline B rail(int i,int n,int high){
    double d=high?.03:.01;
    bool strong=(i%2==high);
    return high+sym(d*(strong?.6:1)*(i==n?.49:1));
}
inline B branchSpeed(const Link& a,const Link& b,Message l,Message r){
    B pivot=1+a.a+b.b-a.l*l.k-b.r*r.k;
    require(pivot.lo>0,"source face pivot");
    B v=(a.f+b.h-a.l*l.p-b.r*r.p)/pivot;
    return a.u-a.e*l.p-(a.d-a.e*l.k)*v;
}
inline void rails(bool mixed=false){
    for(int high:{0,1})for(int i:{3,4})for(int n:{i,i+1,i+2,i+3}){
        if(high&&n<i+2)continue; // high rows are left of active pair
        if(mixed&&(high||n%2||n>i+2))continue;
        Circuit c{n,30,0,0,mixed};
        B p=rail(i-1,n,high),x=rail(i,n,high),q=rail(i+1,n,high);
        auto a=c.pair(i,p,x,branchRail()),b=c.pair(i+1,x,q,branchRail());
        B right=sym(Pmax(high)),slope(0,Kmax);
        if(mixed){
            Message tail{};
            for(int j=n;j>i;j--){
                Link u=c.pair(j,rail(j-1,n,0),rail(j,n,0),branchRail());
                Link v=c.pair(j+1,rail(j,n,0),rail(j+1,n,0),branchRail());
                B d=1+u.a+v.b-v.r*tail.k;require(d.lo>0,"stack tail");
                tail={(u.f+v.h-v.r*tail.p)/d,u.l/d};
                require(fits(tail,0),"stack tail messages");
            }
            right=tail.p;slope=tail.k;
        }
        if(c.stack(i))for(int side:{0,1}){
            auto h=c.pair(i,p,x,endp(branchRail(),side));
            B rate=branchSpeed(h,b,reserve(high),{right,B(0,Kmax)});
            require(side?rate.hi<0:rate.lo>0,"source rail");
        }
        B d=1+a.a+b.b;
        B F=a.f+b.h,P=sym(Pmax(high)),K(0,Kmax);
        auto check=[&](B prev,B next,int dir){
            B den=d-prev*(dir?slope:K);
            Message msg{(F-prev*(dir?right:P))/den,next/den};
            if(!fits(msg,high))printf("message %d %d %d %d %.9g %.9g\n",high,i,n,dir,msg.p.mag(),msg.k.hi);
            require(den.lo>0&&fits(msg,high),"remote propagation");
        };
        if(i<n)check(a.l,b.r,0);check(b.r,a.l,1);
        require((d-a.l*K-b.r*K).lo>0,"remote pivot");
        for(int upper:{0,1}){
            double y=endp(x,upper);
            a=c.pair(i,p,y,branchRail());b=c.pair(i+1,y,q,branchRail());
            B num=a.f+b.h-a.l*P-b.r*right;
            if(upper?num.hi>=0:num.lo<=0)fprintf(stderr,"remote %d/%d upper %d [%g,%g] f %g h %g l %g r %g\n",i,n,upper,num.lo,num.hi,a.f.mag(),b.h.mag(),a.l.mag(),b.r.mag());
            require(upper?num.hi<0:num.lo>0,"remote face");
        }
    }
}
