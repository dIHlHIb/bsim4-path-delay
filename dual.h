#pragma once
#include "interval.h"
inline B meet(B a,B b){return {max(a.lo,b.lo),min(a.hi,b.hi)};}
struct D{
    B v,x,g,c;
    D(B a=0):v(a),c(a){}
    D(double a):D(B(a)){}
    D(B a,B b,B d,B e):v(a),x(b),g(d),c(e){}
};
inline B range(D a){return a.v;}
inline D hull(D a,D b){return {hull(a.v,b.v),hull(a.x,b.x),hull(a.g,b.g),hull(a.c,b.c)};}
inline D operator+(D a,D b){return {a.v+b.v,a.x+b.x,a.g+b.g,a.c+b.c};}
inline D operator-(D a){return {-a.v,-a.x,-a.g,-a.c};}
inline D operator-(D a,D b){return a+(-b);}
inline D operator*(D a,D b){return {a.v*b.v,a.x*b.v+a.v*b.x,a.g*b.v+a.v*b.g,a.c*b.c};}
inline D operator/(D a,D b){
    B w=inv(b.v),v=a.v*w;
    return {v,(a.x-v*b.x)*w,(a.g-v*b.g)*w,a.c/b.c};
}
inline D sq(D a){return {sq(a.v),2*a.v*a.x,2*a.v*a.g,sq(a.c)};}
inline D un(D a,B v,B s,B c){return {v,s*a.x,s*a.g,c};}
inline D root(D a){B r=root(a.v);return un(a,r,.5/r,root(a.c));}
inline D ex(D a){B r=ex(a.v);return un(a,r,r,ex(a.c));}
inline D ln(D a){return un(a,ln(a.v),inv(a.v),ln(a.c));}
inline D pos(D a){return a.v.lo>=0?a:a.v.hi<=0?D(0):hull(a,0);}
inline bool test_dc=false;
inline B clipExp(B x){
    if(test_dc)require(x.hi< -34||x.lo>34||x.mag()<34,"DC exponent");
    if(x.hi< -34)return dec(1.713908431e-15);
    if(x.lo>34)return dec(5.834617425e14);
    B v=ex(x);
    if(x.lo<=-34)v=hull(v,dec(1.713908431e-15));
    if(x.hi>=34)v=hull(v,dec(5.834617425e14));
    return v;
}
