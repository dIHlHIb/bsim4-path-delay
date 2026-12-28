#pragma once
#include "constants.h"
#include "atlas.h"
inline void dc(){
  test_dc=true;
  auto box=[](int k,B x,B g){
     Device c(k==0); B f,j;
     bool first=true;
     for(double a=g.lo;a<g.hi;){
        double b=min(g.hi,a+1./512);
        Result m=at(c,x,{a,b},false);
        B d=m.core.v+m.rest;
        f=first?d:hull(f,d);j=first?m.fg:hull(j,m.fg);first=false;a=b;
     }
     return std::make_pair(f,j);
  };
  B r(.00000005,.0002),w=sym(.0301);
  for(int k:{0,1}){
    printf("%c flat %g\n","np"[k],Device(!k).flat.mid());
    B tail=box(k,r,1-r+w).second-box(!k,1-r,r+w).second;
    for(double z:{.00000005,.0002}){
        B f=box(k,1-B(z),r+w).first-box(!k,z,1-r+w).first;
        B both=f+hull(tail,B(0));
        require(z==r.lo?both.lo>0:both.hi<0,"DC sign");
#ifdef LEAN_DC
        printf("\nFACE %d %a %a %a\n",k,z,both.lo,both.hi);
#endif
        printf("%c x=%g own [%g,%g] tail [%g,%g]\n","np"[k],z,f.lo,f.hi,tail.lo,tail.hi);
    }
  }
  test_dc=false;
}
// Full DC currents (not Schur-complemented). On stack stages the top
// device drives the output and the source, and draws input gate current.
inline void branchDC(){
    test_dc=true;
    B r(.00000005,.0002),w=sym(.0301);
    auto box=[](int k,B x,B g){
        Device c(!k); B f,j;
        for(double a=g.lo;a<g.hi;){
            double b=min(g.hi,a+1./512);
            Result m=at(c,x,{a,b},false);
            B d=m.core.v+m.rest;
            f=a==g.lo?d:hull(f,d);j=a==g.lo?m.fg:hull(j,m.fg);a=b;
        }
        return std::make_pair(f,j);
    };
    for(int i:{2,3,4})for(double v:{r.lo,r.hi}){
        int k=(i-1)%2;
        B f=box(k,1-B(v)-(i>2?r:B(0)),r+w-(i>2?r:B(0))).first-box(!k,v,1-r+w).first;
        if(i>2){
            if(v==r.lo)(void)box(!k,r,w); // no DC switch inside this box either
            f=f-box(!k,v,w).first;
        }
        if(i<4)f=f+box(k,r,1-r+w).second-box(!k,1-r-r,r+w-r).second;
        printf("DC mixed %d %g X [%.9g,%.9g]",i,v,f.lo,f.hi);
        if(i>2){
            auto u=box(k,1-r-v,r+w-v);
            B s=u.first+u.second-fingers*box(k,v,1+w).first;
            printf(" S [%.9g,%.9g]",s.lo,s.hi);fflush(stdout);
            require(v==r.lo?s.lo>0:s.hi<0,"source DC");
#ifdef LEAN_DC
        printf("\nFACE %d %a %a %a\n",i+2,v,s.lo,s.hi);
#endif
        }
        puts("");fflush(stdout);
        require(v==r.lo?f.lo>0:f.hi<0,"mixed DC");
#ifdef LEAN_DC
        printf("\nFACE %d %a %a %a\n",i,v,f.lo,f.hi);
#endif
    }
    test_dc=false;
}
