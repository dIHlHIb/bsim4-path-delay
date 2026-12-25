// Independent floating point diagnostic. Drop and gate are relative to the
// external source, after reflection for p. No interval or replay code.
#pragma once
#include <algorithm>
#include <cmath>
#include <complex>
namespace ref {
using std::exp; using std::log; using std::sqrt; using std::pow; using std::real;
template<class T> T sqr(T z){return z*z;}
template<class T> T theta(T z){ T v=exp(z);return v/(sqr(v-1.)+2.*1.713908431e-15*v); }
template<class T> T poly(T v,double start,double coeff){
    if(real(v)<=start)return v;
    T p=coeff*(sqrt(1.+2.*(v-start)/coeff)-1.);
    T h=1.07-.5*p*p/coeff;
    return v-1.12+.5*(h+sqrt(h*h+.224));
}
template<class T> T vd(T sat,T d,double delta){
    T h=sat-d-delta,r=sqrt(sqr(h)+4.*delta*sat);
    return real(h)>=0?sat-(r+h)*.5:sat*(1.-2.*delta/(r-h));
}
inline double ce(double z){return z>34?5.834617425e14:z< -34?1.713908431e-15:exp(z);}
struct Device{
    bool p;
    static constexpr double si=1.03594e-10, e=1.60219e-19, ox=8.85418e-12*3.9,
        temp=300.15, vt=8.617087e-5*temp, W=990e-9,L=17.5e-9, toxp=1.e-9;
    double tox=p?1.3e-9:1.25e-9, nd=p?2.44e18:3.24e18,nom=p?.49158:.46893;
    double cox=ox/tox,ni=1.45e10*exp(21.5565981-(1.16-.000702*temp*temp/(temp+1108))/(2*vt)),
        phi=.4+vt*log(nd/ni),ps=sqrt(phi),vbi=vt*log(2.e20*nd/(ni*ni)),
        dep0=sqrt(2*si*phi/(e*nd*1e6)),ratio=L/sqrt(si*dep0/cox),
        zero=nom-(vbi-phi)*theta(2*ratio)-phi-.4*ps,
        dshift=.0055*theta(.1*ratio),dout=.001*(1+theta((p?.56:.5)*ratio)),
        start=(p?.55:-.55)+phi, kpoly=1.6021766208e-19*si*1e29/sqr(cox),
        capshift=std::max(0.,4*(nom-start)), k2=p?-.01:0.,
        overlap=1.1e-10+2*ox/3.141592654*std::log1p(.4e-6/tox),
        al=pow(nd/2e16,-.25)*10., debye=sqrt(si*vt/(e*1.e6*nd))/3.,
        acv=1.+pow(1e-7/L,.6),star=.5+atan(.05)/3.141592654,
        vs=p?150000.:170000.,rs=77.5*(1+sqrt(1.01)),wc=vs*W*cox*rs,
        lit=sqrt(3*14e-9*tox);
    explicit Device(bool isp):p(isp){}
    template<class T> T cap(T g)const{
        T tc=1.9e-9/(1.+pow((g+capshift)/.2,.7));
        return 1./(toxp/ox+tc/si);
    }
    template<class T> T over(T z)const{
        T h=z+.02,f=(h-sqrt(h*h+.08))*.5;
        return W*(overlap*z+2.653e-10*(z-f-.015*(sqrt(1.-4.*f/.03)-1.)));
    }
    template<class T> struct Bias{
        T d,b,g,n,th,bulk,geom,k,den,fbe;
        const Device& c;
        Bias(const Device& dev,T x,T y,bool rev):c(dev){
            d=rev?-x:x;
            T bs=rev?d:T(0.);
            g=poly(y+bs,c.start,c.kpoly);
            T l=bs+29.999;
            T z=-30.+.5*(l+sqrt(l*l+.12));
            T t=.95*c.phi-z-.001;
            b=.95*c.phi-.5*(t+sqrt(t*t+.0038*c.phi));
            T s=sqrt(c.phi-b),dep=c.dep0*s/c.ps;
            n=1.+(c.p?2.1:2.22)*si/(dep*c.cox);
            T lt=sqrt(si*dep/c.cox)*(1.+(c.p?-.032:0.)*b);
            th=c.nom+.4*(s-c.ps)-c.k2*b-theta(2.*L/lt)*(c.vbi-c.phi)-c.dshift*d
                 -n*vt*log(L/(L+(c.p?1.e-11:1.e-10)*(1.+exp(-(c.p?.05:.1)*d))));
            geom=L/(L+2.*sqrt(14.e-9*dep)); k=.2/s+c.k2;
            den=1.+(c.p?-.047:.04)*b;
            bulk=1.+k*geom;
            T a=c.zero-g+b-.02;
            fbe=c.zero-.5*(a+sqrt(a*a-.08*c.zero));
        }
        T eff(bool cv)const{
            double m=cv?.5:c.star,off=cv?.02:c.p?-.126:-.13;
            T v=g-th,s=n*vt;
            return s*log(1.+exp(m*v/s))/(m+n*c.cox/(si/c.dep0)*exp((off-(1.-m)*v)/s));
        }
    };
    template<class T> struct Pair{T d,g;};
    template<class T> Pair<T> charge(T x,T y,bool rev,double reg=0)const{
        Bias<T> a(*this,x,y,rev);
        T v=a.eff(true),bulk=a.bulk/a.den*acv;
        T dl=vt*log(1.+(.8*ps+v)*v/(15.*vt*.16)),q=v-dl-.001;
        T u=.5*(q+sqrt(q*q+.004*v)),ds=vd(u/bulk,a.d,.02);
        T f=bulk*ds,h=u-.5*f+reg,scale=cap(v)*W*L;
        T gi=scale*(u-.5*f+f*f/(12.*h));
        T bi=scale*(1.-bulk)*ds*(.5-f/(12.*h));
        T src=-.5*scale*(u*(2.*f*f/3.+u*(u-4.*f/3.))-2.*f*f*f/15.)/(h*h);
        T drain=-(gi+src);
        T ht=debye*exp(al*(a.g-a.b-zero)),m=debye-ht-1.e-12;
        ht=debye-.5*(m+sqrt(m*m+4.e-12*debye));
        T area=W*L/(toxp/ox+ht/si);
        T ac=area*(a.fbe-zero),sub=area*.4*(sqrt(.04+a.g-a.fbe-a.b-v)-.2);
        T gd=over(y-x);
        T j=rev?x*(5e-17+6.5e-16-.5*x*(.5*5e-17+.33*6.5e-16)):
           1e-16*(sqrt(1.+x)-1.)+6.5e-16*(pow(1.+x,.67)-1.)/.67;
        return {1.e15*((rev?src:drain)+j-gd),1.e15*(gi-bi+ac+sub+gd+over(y)+2.56e-11*L*y)};
    }
    Pair<double> current(double x,double y,bool rev)const{
        Bias<double> a(*this,x,y,rev);
        double u=a.eff(false),b=(a.bulk-a.k*(p?1.e-20:0.)*pow(a.geom,3)*u)/a.den;
        double field=(u+2*a.th)/tox,mu=(p?.02:.054)/(1+field*((p?2e-9:6e-10)+(p?5e-19:1.2e-18)*field));
        double el=2*vs*L/mu,w=u+2*vt;
        double A=2*b*b*wc,B=w+b*el+3*b*wc*w,C=w*(el+2*wc*w);
        double sat=(B-sqrt(B*B-2*A*C))/A,ds=a.d==0?0:vd(sat,a.d,.01),v=a.d-ds;
        double g=mu*cap(u)*W/L*u*(1.-.5*b*ds/w)/(1+ds/el),id=g/(1+g*rs);
        double fp=1/(1+.2*sqrt(L)/w),pv=1+1.e-20*u/el;
        double vsat=(el+sat+2*wc*u*(1-.5*b*sat/w))/(1+wc*b);
        double cl=v>1.e-10?fp*pv*(1+rs*id)*(L+sat*L/el)/((p?.12:.02)*lit):5.834617425e14;
        double va=vsat+(v>1.e-10?cl*v:cl);
        double dibl=(w-w*b*sat/(w+b*sat))/dout*pv/(1+(p?3.4e-8:-.005)*a.b);
        double dits=fp*(1+(1+2.3e6*L)*exp(.23*a.d))/.08;
        id*=ds*(1+v/dibl)*(1+v/dits)*(1+log(va/vsat)/cl);
        double sub=(.074+.005*L)/L*v*(v>30./34?exp(-30/v):1.713908431e-15)*id;
        id*=1+v*(p?9.58e-7:1.e-7)/L/(v>8.14e8*lit/34?exp(8.14e8*lit/v):5.834617425e14);
        double ef=(x-poly(y,start,kpoly)-.8)/(3*tox),gidl=ef<=0||x<=0?0:x*x*x/(.0002+x*x*x)*2.e-10*ef*(2.1e9/ef<100?exp(-2.1e9/ef):3.720075976e-44);
        double diode=1.13e-16*(1-ce(-x/vt));
        double vox=u+.4*(sqrt(.04+a.g-a.fbe-a.b-u)-.2),acc=zero-a.fbe;
        auto aux=[](double v,double s){return v>34*s?v:s*std::log1p(ce(v/s));};
        auto amp=[&](double v){double t=p?.010687:.02,l=p?.0012607:.0025,k=p?.0008:.002;
            return (p?3.42537e-7:4.97232e-7)*W/(tox*tox)*ce(-(p?1.16645e12:7.45669e11)*tox*(t+(t*k-l)*v-l*k*v*v));};
        auto edge=[&](double v){double j=sqrt(sqr(v-vt*log(500.))+.0001);return 3.75e-9*v*j*amp(j);};
        double igc=L*amp(vox)*(rev?y-x:y)*aux(a.g-nom,vt)/(ds*ds+.0002),s=exp(-ds);
        double igd=igc*(1.-s-ds*s+.0001),igs=igc*(s-1.+ds+.0001);
        double igb=4.97232e-7*W*L/sqr(tox)*y*(
            aux(zero-a.g+a.b,vt)*ce(-7.45669e11*tox*(.012-.0028*acc)*(1+.002*acc))+
            .75610*aux(vox-1.1,3*vt)*ce(-7.45669e11*tox*1.31724*(.014-.004*vox)*(1+.004*vox)));
        return {1.e3*((rev?-id-igs:id+sub-igd)+gidl+diode-edge(y-x)),1.e3*(igs+igd+edge(y-x)+edge(y)+igb)};
    }
};
struct Sample{double id,ig,dd,dg,gd,gg;};
inline Sample at(const Device& c,double x,double y,bool reverse){
    using Z=std::complex<double>;
    constexpr double h=1.e-22;
    auto a=c.charge(Z(x,h),Z(y),reverse),b=c.charge(Z(x),Z(y,h),reverse);
    auto j=c.current(x,y,reverse);
    return {j.d,j.g,a.d.imag()/h,b.d.imag()/h,a.g.imag()/h,b.g.imag()/h};
}
inline const Device dev[2]={Device(false),Device(true)};
}

struct Ref{double d,g,q,h;};
inline Ref pointValue(int type,double x,double v){
    auto& dev=ref::dev[type<0];
    auto i=dev.current(x,v,x<0);
    auto q=dev.charge(x,v,x<0,1.e-20);
    return {i.d,i.g,q.d,q.g};
}
