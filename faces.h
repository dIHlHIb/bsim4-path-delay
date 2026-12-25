#pragma once
#include "rails.h"
struct Span{
    int lo,hi;
    Span(int n,int k,bool mixed=false):lo(k?max(1,k-window):1),hi(k?min(n,k+window):n){if(mixed&&hi>=n-2)hi=n;}
    void shift(Band& z,int n,int k){
        auto expand=[&](int i,int high){
            B b=rail(i,n,high);
            require(z.x[i].lo>=b.lo&&z.x[i].hi<=b.hi,"remote entry");
            z.x[i]=b;
            if(k==1){
                B s=branchRail();
                require(z.s[i].lo>=s.lo&&z.s[i].hi<=s.hi,"branch remote entry");
                z.s[i]=s;
            }
        };
        if(k==1)for(int i=hi+1;i<=n;i++)expand(i,0);
        if(lo>1)expand(lo-1,1);
    }
};
struct Field{
    const Circuit& c;
    const Band& t;
    Link e[L+1];
    Message u[L],v[L];
    static Message fromLeft(Message a,Link h,Link j){
        B d=1+h.a+j.b-h.l*a.k;
        require(d.lo>0,"left pivot");
        return {(h.f+j.h-h.l*a.p)/d,j.r/d};
    }
    static Message fromRight(Message a,Link h,Link j){
        B d=1+h.a+j.b-j.r*a.k;
        require(d.lo>0,"right pivot");
        return {(h.f+j.h-j.r*a.p)/d,h.l/d};
    }
    Field(const Circuit& c,const Band& t,int time,int k=0):c(c),t(t){
        Span b(c.n,k,c.mixed);span=b;
        u[0].p=c.slew(time);
        if(b.lo>1)u[b.lo-1]=reserve(1);
        if(b.hi<c.n)v[b.hi+1]=reserve(0);
        for(int i=b.lo;i<=b.hi+1;i++)e[i]=c.pair(i,t.x[i-1],t.x[i],t.s[i]);
        for(int i=b.lo;i<=b.hi;i++)u[i]=fromLeft(u[i-1],e[i],e[i+1]);
        for(int i=b.hi;i>=b.lo;i--)v[i]=fromRight(v[i+1],e[i],e[i+1]);
        auto edge=[&](int i,int high,Message m){
            B x=t.x[i],box=rail(i,c.n,high);
            if(x.lo<box.lo||x.hi>box.hi||!fits(m,high)){
                fprintf(stderr,"edge %d %d: x %.6g %.6g vs %.6g %.6g p %.6g k %.6g\n",k,i,x.lo,x.hi,box.lo,box.hi,m.p.mag(),m.k.hi);
                require(false,"remote interface");
            }
        };
        if(b.lo>1)edge(b.lo,1,v[b.lo]);
        if(b.hi<c.n)edge(b.hi,0,u[b.hi]);
    }
    Span span{1,0};
    B internal(int i,B bound)const{
        Link h=c.pair(i,t.x[i-1],t.x[i],bound);
        Message l=i==span.lo?u[i-1]:fromLeft(u[i-2],e[i-1],h);
        return branchSpeed(h,e[i+1],l,v[i+1]);
    }
    B face(int i,B bound,bool y)const{
        B a=c.left(i),b=c.right(i),p=t.x[i-1],r=t.x[i+1],x=t.x[i];
        if(y){
            B m=bound-a*p-b*r;
            if(m.lo>x.hi||m.hi<x.lo)return {0};
            x=meet(m,x);
        }else x=bound;
        if(c.paired(i)){
            B target=y?bound:t.y[i];
            B q=(target-x-b*r)/a;
            if(q.hi>=p.lo&&q.lo<=p.hi)p=meet(p,q);
            if(i<c.n){
                q=(target-x-a*p)/b;
                if(q.hi>=r.lo&&q.lo<=r.hi)r=meet(r,q);
            }
        }
        Link h=c.pair(i,p,x,t.s[i]),j=c.pair(i+1,x,r,t.s[i+1]);
        Message l=i==span.lo?u[i-1]:fromLeft(u[i-2],e[i-1],h);
        Message w=i==span.hi?v[i+1]:fromRight(v[i+2],j,e[i+2]);
        B diag=1+h.a+j.b,F=h.f+j.h;
        B den=diag-h.l*l.k-j.r*w.k;
        require(den.lo>0,"face pivot");
        B vel=(F-h.l*l.p-j.r*w.p)/den;
        if(!y)return vel;
        B scale=(1-a*l.k-b*w.k)/den;
        return scale*F+(a-scale*h.l)*l.p+(b-scale*j.r)*w.p;
    }
};
