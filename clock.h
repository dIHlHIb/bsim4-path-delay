#pragma once
#include "path.h"
// On one section integrate d(t+lambda*(x-y))/dr. The lambda fit is
// heuristic. Its result is read as exact binary64, including the end term.
struct Vertex{B t,z;};
struct Tile{
    B distance,x,y;
    Vertex point[8];
    B rate(B lambda,B slope)const{
        B v;
        for(int j=0;j<8;j++){
            B m=point[j].t+lambda*point[j].z;
            v=j?hull(v,m):m;
        }
        return (v+slope)*distance;
    }
};
struct Piece{
    std::vector<Tile> tiles;
    B basic;
    double guess(double end,int m)const{
        // Least squares slope of the center rate against distance.
        double x=0,y=0,xx=0,xy=0;
        for(auto& z:tiles){
            double a=z.distance.mid(),b=0;
            for(auto p:z.point)b+=p.t.mid()+end*p.z.mid();
            b*=a/8;
            x+=a;y+=b;xx+=a*a;xy+=a*b;
        }
        double n=tiles.size(),v=n*xx-x*x;
        double d=(n*xy-x*y)/(v+.000025*n*n);
        return std::clamp(end+d/m,-12.,12.);
    }
    B adjusted(double a,double b,int m)const{
        B r,slope=(B(b)-a)*m,lambda=hull(B(a),B(b));
        bool first=true;
        for(auto& z:tiles){
            B rate=z.rate(lambda,slope);
            r=first?rate:hull(r,rate);
            first=false;
        }
        require(!first,"missing rate");
        return r;
    }
};
struct Timing{
    B init;
    std::vector<Piece> steps;
    int prefix=0;
    B sum(int count,int m)const{
        B plain=0,tilt=0;
        double b=0;
        for(int j=count-1;j>=0;--j){
            const auto& s=steps[j];
            double a=s.guess(b,m);
            tilt=tilt+s.adjusted(a,b,m);
            plain=plain+s.basic;b=a;
        }
        return meet(plain/m,tilt/m+b*init);
    }
    B range(int m)const{
        B z=sum(steps.size(),m);
        if(prefix<int(steps.size()))z.lo=sum(prefix,m).lo;
        return z;
    }
};
