// Non-certifying independent reference check for the affine models.
// Includes exchanged modes, gate signs, source shifts and parallel drains.
#include "reference.h"
#include "affine.h"
#include <random>
int main(){
    guard();generate();std::mt19937 mt(99117);
    auto u=[&](){return mt()/4294967296.;};
    auto inside=[&](B b){return b.lo+(b.hi-b.lo)*u();};
    long count=0,reverse=0;
    for(int k=0;k<1800;k++){
        if(!(k%20))guard();
        int i=15+k%2;
        Circuit c{16,k%4<2?10:30,40,200,(k/4)%2!=0,k/8%3-1};
        double w=c.mv*.001;
        Band a;
        for(int l:{i-1,i})a.x[l]=B(1.10*u()-.05)+sym(.045*u());
        if(c.mixed)a.s[i]=B(.025*u())+sym(.009*u());
        Jets z(c,a,i,i);
        double p=inside(a.x[i-1]),x=inside(a.x[i]),source=inside(a.s[i]);
        for(int j:{0,1}){
            int s=j?-1:1,pol=((i-1)%2)^j?-1:1;
            double off=c.corner?0:w*(2*u()-1);
            double d=(j?x:1-x)-(j?0:source);
            double g=(j?1-p:p)+off+s*c.corner*w-(j?0:source);
            Ref r=pointValue(pol,d,g);
            if(c.mixed&&j){
                Ref t=pointValue(pol,x,c.corner?-c.corner*w:(2*u()-1)*w);
                r.q+=t.q;r.d+=t.d;
            }
            auto check=[&](Model m,double ref,const char* why){
                B body=m.c+m.x*(-s*(B(x)-z.mid[i]))+m.g*(s*(B(p)-z.mid[i-1])+off);
                require(ref>=body.lo&&ref<=body.hi,why);
            };
            auto& v=z.dev[i][j];
            check(v.d,r.q,"Qd");check(v.h,r.h,"Qg");check(v.f,r.d,"Id");
            require(v.leak.lo<=r.g&&v.leak.hi>=r.g,"Ig");
            ++count;reverse+=d<0;
        }
    }
    printf("PASS %ld terminal sets, %ld reverse\n",count,reverse);
}
