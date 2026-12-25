#pragma once
#include "branch.h"
#include <array>
#include <chrono>
using Clock=std::chrono::steady_clock;
double elapsed(Clock::time_point t){return std::chrono::duration<double>(Clock::now()-t).count();}
constexpr int L=34;
#ifdef DIAGNOSE
double padding=2e-12; int window=5;
#else
constexpr double padding=2e-12; constexpr int window=5;
#endif
using Vec=std::array<B,L>;
struct Band{Vec x,y,s;};

struct Circuit{
    int n,mv,m;
    int sections;
    bool mixed=false;
    int corner=0;
    B bias(int j)const{return B((j?-1:1)*mv*corner)/1000;}
    const char* kind()const{
        if(mixed)return corner>0?"MIXF":corner<0?"MIXS":"MIX";
        return corner>0?"INVF":corner<0?"INVS":"INV";
    }
    bool stack(int i)const{return mixed&&i>=n-1&&i<=n;}
    double left(int i)const{return i==n?.3125:.1875;}
    double right(int i)const{return i==n?0:.15625;}
    bool paired(int i)const{return n>1;}
    Link pair(int i,B p,B x,B s=0)const{
        if(i>n||i<1)return {};
        require(x.lo>-.148&&x.hi<1.148&&p.lo>-.148&&p.hi<1.148,"box");
        // Charge proxy is within 1e-12 V of literal voltages.
        B w=sym(up(mv*.001+padding)),z=x+sym(padding);
        B wd=corner?bias(0)+sym(padding):w,wo=corner?bias(1)+sym(padding):w;
        int k=(i-1)%2;
        if(stack(i))return stackLink(k,p,x,s,wd,wo);
        Tab d=query(k,1-z,p+wd),o=query(1-k,z,1-p+wo);
        return {d.a+o.a,d.l+o.l,d.b+o.b,d.r+o.r,d.f-o.f,o.j-d.j};
    }
    Band start()const{
        Band t;
        for(int i=1;i<=n;i++)t.x[i]={0,.000201};
        for(int i=1;i<=n;i++){ t.y[i]=obs(t.x,i);if(stack(i))t.s[i]={0,.000201}; }
        return t;
    }
    B obs(const Vec& x,int i)const{return x[i]+left(i)*x[i-1]+right(i)*x[i+1];}
    B input(int step)const{return step>=10*m?B(1):B(step)/(10*m);}
    B slew(int step)const{return step>=10*m?B(0):inv(10);}
    Band slab(const Band& a,const Band& b,int lo=0,int hi=-1)const{
        Band z;
        for(int i=lo;i<=(hi<0?n:hi);i++){
            z.x[i]=hull(a.x[i],b.x[i]);z.y[i]=hull(a.y[i],b.y[i]);z.s[i]=hull(a.s[i],b.s[i]);
        }
        return z;
    }
    void project(Band& z)const{
        if(n==1)return;
        auto& x=z.x;
        for(int pass=0;pass<2;pass++)for(int i=1;i<=n;i++){
            B p=left(i),q=right(i);
            x[i]=meet(x[i],z.y[i]-p*x[i-1]-q*x[i+1]);
            if(i>1)x[i-1]=meet(x[i-1],(z.y[i]-x[i]-q*x[i+1])/p);
            if(i<n)x[i+1]=meet(x[i+1],(z.y[i]-x[i]-p*x[i-1])/q);
            z.y[i]=meet(z.y[i],obs(x,i));
        }
    }
};
struct Restart{
    Band z;int count=0,first=0,last=0;
};
inline double endp(B x,int s){return s?x.hi:x.lo;}
