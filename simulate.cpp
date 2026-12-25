// Diagnostic physical-voltage simulator. Interpolate the floating-point model on
// each side separately. Cubic local interpolation of I,Q, RK4 in voltages.
#include "reference.h"
#include <cstdio>
#include "guard.h"
#include <random>
#include <array>
#include <vector>
#include "constants.h"
constexpr int L=36;
using Vec=std::array<double,L>;
using Off=std::array<double,2*L+2*(fingers+1)>;
struct Eval{double f,h,ax,ag,bx,bg;};
struct Table{
 int G,N,P;
 std::vector<Ref> z[2];
 void init(int g){
   G=g;P=G/4;N=G+2*P+1;
   for(int k=0;k<2;k++){
     z[k].resize(N*N);
     for(int i=0;i<N;i++){
       guard();for(int j=0;j<N;j++)z[k][i*N+j]=pointValue(k?-1:1,(i-P)*1./G,(j-P)*1./G);
     }
   }
 }
 static void wt(double t,double* a,double* b){
    a[0]=(-2+t*(3-t))*t/6;a[1]=1+t*(-.5+t*(-1+.5*t));
    a[2]=t*(1+t*(.5-.5*t));a[3]=t*(-1+t*t)/6;
    b[0]=-1./3+t*(1-.5*t);b[1]=-.5+t*(-2+1.5*t);
    b[2]=1+t*(1-1.5*t);b[3]=-1./6+.5*t*t;
 }
 Eval eval(int k,double x,double g)const{
   int i=int(std::floor(x*G))-1,j=int(std::floor(g*G))-1;
   i=x<0?std::min(i,-3):std::max(i,0);
   if(i< -P||i+P+3>=N||j< -P||j+P+3>=N)abort();
   double a[4],b[4],c[4],v[4];wt(x*G-i-1,a,b);wt(g*G-j-1,c,v);
   Eval s{};
   for(int r=0;r<4;r++){
      const Ref* h=z[k].data()+(i+P+r)*N+j+P;
      double f=0,p=0,q=0,l=0,d=0,e=0;
      for(int t=0;t<4;t++){
        f+=c[t]*h[t].d;p+=c[t]*h[t].g;q+=c[t]*h[t].q;l+=c[t]*h[t].h;
        d+=v[t]*h[t].q;e+=v[t]*h[t].h;
      }
      s.f+=a[r]*f;s.h+=a[r]*p;s.ax+=b[r]*q;s.bx+=b[r]*l;s.ag+=a[r]*d;s.bg+=a[r]*e;
   }
   s.f*=k?-1:1;s.h*=k?-1:1;s.ax*=G;s.bx*=G;s.ag*=G;s.bg*=G;return s;
 }
} t;
int n;bool mixed;
// Physical-voltage solver. Add physical source KCL for isolated wells.
// Internal charge and currents are minus the sum of drain and gate for
// the upper device, plus the parallel on-group at the rail and the shunt.
Vec speed(const Vec& x,double u,double du,const Off& off){
    Vec f{},a{},b{},c{},y{};
    Vec hs{},hp{},ds{},dp{};
    for(int i=1;i<=n;i++){
        double v=i==1?u:x[i-1];
        a[i]+=1;
        for(int k=0;k<2;k++){
            int s=k?-1:1;
            bool stack=mixed&&i>n-2&&k==(i-1)%2;
            int r=i+2;
            double src=stack?x[r]:k;
            auto g=t.eval(k,s*(x[i]-src),s*(v+off[2*i+k]-src));
            f[i]-=g.f;f[i-1]-=g.h;
            a[i]+=g.ax;b[i]+=g.ag;
            a[i-1]+=g.bg;c[i-1]+=g.bx;
            if(!stack)continue;
            int m=2*n+2+(i-(n-1))*(fingers+1);
            auto opp=t.eval(!k,-s*(x[i]-(1-k)),-s*off[m]);
            f[i]-=opp.f;a[i]+=opp.ax;
            f[r]=g.f+g.h;
            ds[i]=-g.ax-g.bx;dp[i]=-g.ag-g.bg;
            a[r]=1-ds[i]-dp[i];
            hs[i]=-g.ax-g.ag;hp[i]=-g.bx-g.bg;
            for(int j=1;j<=fingers;j++){
                auto rail=t.eval(k,s*(x[r]-k),1+s*off[m+j]);
                f[r]-=rail.f;a[r]+=rail.ax;
            }
            // Eliminate this branch.
            f[i]-=hs[i]*f[r]/a[r]; f[i-1]-=hp[i]*f[r]/a[r];
            a[i]-=hs[i]*ds[i]/a[r]; b[i]-=hs[i]*dp[i]/a[r];
            c[i-1]-=hp[i]*ds[i]/a[r]; a[i-1]-=hp[i]*dp[i]/a[r];
        }
    }
    f[1]-=b[1]*du;
    for(int i=2;i<=n;i++){
       double l=b[i]/a[i-1];a[i]-=l*c[i-1];f[i]-=l*f[i-1];
    }
    for(int i=n;i>=1;i--)y[i]=(f[i]-c[i]*y[i+1])/a[i];
    if(mixed)for(int i=n-1;i<=n;i++)y[i+2]=(f[i+2]-ds[i]*y[i]-dp[i]*y[i-1])/a[i+2];
    return y;
}
double run(const Off& off,int m){
    Vec x{};for(int i=1;i<=n;i++)x[i]=i%2;
    if(mixed)x[n+2]=1;
    int last=n+2*mixed;
    auto adv=[&](double h,double u,double du){
        auto add=[&](Vec b,double k){
          Vec y=x;for(int i=1;i<=last;i++)y[i]+=k*b[i];return y;
        };
        auto a=speed(x,u,du,off);
        auto b=speed(add(a,h/2),u+du*h/2,du,off);
        auto c=speed(add(b,h/2),u+du*h/2,du,off);
        auto d=speed(add(c,h),u+du*h,du,off);
        for(int i=1;i<=last;i++)x[i]+=h/6*(a[i]+2*b[i]+2*c[i]+d[i]);
    };
    for(int i=0;i<200;i++)adv(.2,0,0);
    for(int l=0;l<220*m;l++){
        if(l%512==0)guard();
        double prev=x[n];adv(1./m,std::min(1.,l/(10.*m)),l<10*m?.1:0.);
        if((x[n]-.5)*(prev-.5)<=0)return (l+(.5-prev)/(x[n]-prev))/m-5;
    }
    abort();
}
int main(){
    guard(); t.init(256);
    int mix,w;
    while(std::scanf("%d%d%d",&mix,&n,&w)==3){
        if((n!=16&&n!=32)||(mix!=0&&mix!=1)||(w!=10&&w!=30))return 2;
        mixed=mix;
        Off v{};
        for(int i=2;i<2+2*n+mix*2*(fingers+1);i++){
            if(std::scanf("%lf",&v[i])!=1||!(std::abs(v[i])<=w*.001))return 2;
        }
        double a=run(v,30),b=run(v,60);
        std::printf("%.12f %.12f\n",a,b);std::fflush(stdout);
    }
    return std::feof(stdin)?0:2;
}
