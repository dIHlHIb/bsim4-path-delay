#pragma once
#include "dual.h"
// Quantities in SI up to the final terminal conversion.
const B pi0=dec(3.141592654), epsSi=dec(1.03594e-10), qe=dec(1.60219e-19);
const B thermal=dec(8.617087e-5)*dec(300.15), tiny=dec(1.713908431e-15), large=dec(5.834617425e14);
inline B atanSmall(B x){
    require(x.mag()<.051,"atan");
    B u=0;
    for(int i=15;i>0;i-=2)u=inv(i)-sq(x)*u;
    return x*u+sym(1e-22);
}
template<class T> T theta(const T &z){
    require(range(z).hi<34,"theta cutoff");
    T e=ex(-z);return e/(sq(1-e)+2*tiny*e);
}
struct Device {
    bool nmos;
    B sign,thresholdEdit;
    #include "params.inc"
    B W=dec(1e-6)-2*wint,L=dec(45e-9)+xl-2*lint,ox=epsrox*dec(8.85418e-12);
    B cox=ox/toxe,cp=ox/toxp;
    B temp=dec(300.15),Eg=dec(1.16)-dec(.000702)*sq(temp)/(temp+1108);
    B ni=dec(1.45e10)*ex(dec(21.5565981)-Eg/(2*thermal));
    B phi=thermal*ln(ndep/ni)+dec(.4),sphi=root(phi),vb=thermal*ln(nsd*ndep/sq(ni));
    B xd=root(2*epsSi*phi/(qe*ndep*1000000)),scale=L/root(epsSi*xd/cox);
    B shift=sign*(vth0+thresholdEdit), polyStart=vfb+phi,vt2=4*(shift-polyStart);
    B eta=eta0*theta(dsub*scale),out=pdiblc1*theta(drout*scale)+pdiblc2;
    B flat=shift-theta(dvt1*scale)*(vb-phi)-phi-k1*sphi;
    B edge=thermal*ln(ngate/nsd),polyK=1000000*dec(1.6021766208e-19)*epsSi*ngate/sq(cox);
    B m=.5+atanSmall(minv)/pi0,lit=root(3*xj*toxe),bulkCV=1+power(dec(1e-7)/L,dec(.6));
    B rs=.5*rdsw*(1+root(dec(1.01))),vel=W*vsat*cox*rs;
    B fringe=2*ox/pi0*ln(1+dec(.4e-6)/toxe);
    B area=dec(1e-13),width=dec(1e-6),per=dec(1.3e-6)-width;
    B is=area*jsd+per*jswd+width*jswgd,bot=area*cjd,side=per*cjswd+width*cjswgd;
    B pre=dec(nmos?4.97232e-7:3.42537e-7)*W/sq(toxe),barrier=-dec(nmos?7.45669e11:1.16645e12)*toxe;
    B debye=root(epsSi*thermal/(qe*ndep*1000000))/3;
    B ac=acde*power(ndep/dec(2e16),-.25)/(100000000*toxp);
    Device(bool n,B change=0):nmos(n),sign(n?1:-1),thresholdEdit(change){
        if(!n)vt2=0;
        require((n?shift-polyStart:polyStart-shift).lo>0 && flat.hi<0,"fixed selectors");
    }
};

template<class T> T depleted(T g,const Device& c){
    T a=pos(g-c.polyStart);
    T loss=2*sq(a/c.polyK)*c.polyK/sq(1+root(1+2*a/c.polyK));
    // Rationalize the smooth cap at 1.12 V. At a=0 the loss is identically zero.
    T h=dec(1.07)-loss;
    return g-2*dec(1.12)*loss/(dec(2.24)-h+root(sq(h)+dec(.224)));
}
template<class T> T satFrac(T d,T sat,B delta){
    return 2*d/(sat+d+delta+root(sq(sat-d-delta)+4*delta*sat));
}
template<class T> T checkedExp(T z){
    require(range(z).mag()<34,"unexpected exp clip");
    return ex(z);
}
template<class T> T centroid(const Device& c,T g){
    T thickness=dec(1.9e-9)/(1+power((g+c.vt2)/(200000000*c.toxp),dec(.7)));
    return c.cp/(1+(c.cp/epsSi)*thickness);
}
// For x=Vds in polarity-normalized coordinates. Vbs=0 in the external circuit.
// The returned quantities are polarity-normalized, mA and fC.
// Physical drain to body bias after polarity normalization. GIDLMOD=0.
// On x>=0 the function increases with x. Evaluate endpoints with outward
// arithmetic and intersect with the exact codomain, even on underflow.
inline B bodyRatio(B x,B c){
    require(c.lo>0,"CGIDL");
    if(x.hi<=0)return 0;
    auto value=[&](double t){
        if(t<=0)return B(0);
        B a=cube(B(t));
        return meet(a/(c+a),B(0,1));
    };
    return B(value(x.lo).lo,value(x.hi).hi);
}
struct Result{D q,qg,core; B rest,fg;};
// Normalized current out through the drain = core + rest. Multiply
// both currents and charges by polarity to obtain physical quantities.
inline Result mos(const Device& c,D x,D gate,bool reverse,B reg=0){
    using T=D;
    auto tight=[&](D a){
        a.v=meet(a.v,a.c+a.x*(x.v-x.c)+a.g*(gate.v-gate.c));
        return a;
    };
    const B h=dec(.001),eps=dec(.02);
    T d=reverse?-x:x, body=reverse?d:T(0);
    T g=tight(depleted(gate+body,c));
    T j=body+30-h;
    T lower=2*body*30/(60-j+root(sq(j)+120*h));
    T top=dec(.95)*c.phi-lower-h;
    T b=2*dec(.95)*c.phi*lower/(dec(1.9)*c.phi-top+root(sq(top)+4*h*dec(.95)*c.phi));
    T r=root(c.phi-b), dep=c.xd*r/c.sphi;
    T n=1+c.nfactor*epsSi/(dep*c.cox),swing=n*thermal;
    require(range(1+c.dvt2*b).lo>.5 && range(1+c.pdiblcb*b).lo>.1,"body branch");
    T shortShift=(c.vb-c.phi)*theta(c.dvt1*c.scale*root(c.xd/dep)/(1+c.dvt2*b));
    T threshold=c.shift+c.k1*(r-c.sphi)-c.k2*b-shortShift-c.eta*d
              +swing*ln(1+c.dvtp0/c.L*(1+ex(-c.dvtp1*d)));
    auto effective=[&](B m,B offset){
        T raw=g-threshold;
        T l=m*raw/swing, e=checkedExp(l);
        T loge=ln(1+e);
        loge=un(l,loge.v,inv(1+inv(e.v)),loge.c);
        return tight(swing*loge/(m+n*(c.cox*c.xd/epsSi)*checkedExp((offset-(1-m)*raw)/swing)));
    };
    T u=effective(c.m,c.voff),v=effective(.5,c.voffcv);
    T geom=c.L/(c.L+2*root(c.xj*dep)), k=.5*c.k1/r+c.k2;
    T bulk0=1+k*geom,den=1+c.keta*b;
    T bulk=(bulk0-k*c.ags*cube(geom)*u)/den,acv=bulk0*c.bulkCV/den;
    require(range(bulk0).lo>.1 && range(acv).lo>1 && range(bulk).lo>.1 && range(den).lo>.1,"bulk smoothing");
    // CTM, XPART=0. Accumulation and substrate terms cancel in Qg+Qb.
    T a=tight(v-thermal*ln(1+v*(2*c.k1*c.sphi+v)/(c.moin*thermal*sq(c.k1)))-h);
    T dr=root(sq(a)+4*h*v);
    T drive=tight(range(a).lo>=0?(a+dr)*.5:2*h*v/(dr-a));
    require(range(drive).lo>0,"CV drive");
    T sc=tight(drive/acv);
    T t=satFrac(d,sc,eps);
    B det=root(sq(sc.v-d.v-eps)+4*eps*sc.v);
    t.v=meet(t.v,B(0,1));
    B td=(1-t.v)/det;
    t.x=td*(d.x-t.v*sc.x);t.g=td*(d.g-t.v*sc.g);t=tight(t);
    T z=1-.5*t+reg/drive;
    T source=.5*(1+t*(B(-4)/3+t*(B(2)/3-B(2)/15*t)))/sq(z);
    // Recompute its derivative in the one independent variable t at reg=0.
    if(reg.zero()){
        D w(t.v,1,0,t.c);
        D f=.5*(1+w*(B(-4)/3+w*(B(2)/3-B(2)/15*w)))/sq(1-.5*w);
        source=un(t,f.v,f.x,f.c);
    }
    T unit=1-.5*t+sq(t)/(12*z);
    T part=reverse?source:unit-source;
    T area=c.W*c.L*centroid(c,v);
    T channel=-area*drive*part;
    auto ovlp=[&](T gd){
        T ov=gd+eps;
        T rt=root(sq(ov)+4*eps);
        T neg=range(ov).lo>0?-2*eps/(ov+rt):.5*(ov-rt);
        T k=root(1-4*neg/c.ckappad);
        T q=c.W*((c.cgdo+c.fringe+c.cgdl)*gd-c.cgdl*(neg+.5*c.ckappad*(k-1)));
        B slope=c.W*(c.cgdo+c.fringe+c.cgdl-c.cgdl*(1-inv(k.v))*.5*(1-ov.v/rt.v));
        return un(gd,q.v,slope,q.c);
    };
    T gd=gate-x,overlap=ovlp(gd);
    T junction=reverse?x*(c.bot+c.side-.5*x*(.5*c.bot+c.mjswd*c.side)):
        2*c.bot*(root(1+x)-1)+c.side*(power(1+x,1-c.mjswd)-1)/(1-c.mjswd);
    T q=channel-overlap+junction;
    // Gate, CTM. For forward body bias Phis=phi-b. VbseffCV=b.
    T fb=c.flat-g+b-eps;
    T drop=tight(.5*(fb+root(sq(fb)-4*eps*c.flat)));
    T u0=g-b-c.flat;
    T h0=checkedExp(c.ac*u0)*c.debye;
    B link=h*c.toxp;
    T l=c.debye-h0-link, r0=root(sq(l)+4*link*c.debye);
    T thick=tight(c.debye-2*link*c.debye/(r0-l));
    T area0=c.W*c.L*c.cp/(1+(c.cp/epsSi)*thick);
    T psi0=tight(u0+drop-v);
    require(psi0.v.lo>0,"qsub");
    T sub0=c.k1*(root(.25*sq(c.k1)+psi0)-.5*c.k1);
    T qg=area0*(sub0-drop)+area*drive*(1-(1-unit)/acv)
        +overlap+ovlp(gate)+c.cgbo*c.L*gate;

    // Extrinsic saturation, positive root via the smaller quadratic solution.
    T field=(u+2*threshold)/c.toxe,mu=c.u0/(1+field*(c.ua+c.ub*field));
    T e=2*c.vsat*c.L/mu,w=u+2*thermal;
    T lin=w+bulk*e+3*c.vel*bulk*w, free=w*(e+2*c.vel*w);
    T sat=2*free/(lin+root(sq(lin)-4*c.vel*sq(bulk)*free));
    require(range(sat).lo>0 && range(mu).lo>0,"saturation");
    T ds=tight(sat*satFrac(d,sat,c.delta));
    T delta=sat-d-c.delta;
    T diff=range(delta).lo>-.01?2*c.delta*d/(delta+root(sq(delta)+4*c.delta*sat)+2*c.delta):d-ds;
    T va=(e+sat+2*c.vel*u*(1-.5*bulk*sat/w))/(1+bulk*c.vel);
    T gc=mu*centroid(c,u)*(c.W/c.L)*u*(1-.5*ds*bulk/w)/(1+ds/e);
    T gl=gc/(1+gc*c.rs),pocket=w/(w+c.fprout*root(c.L)),pv=1+c.pvag*u/e;
    T clm=pocket*pv*(1+c.rs*gl)*c.L*(1+sat/e)/(c.pclm*c.lit);
    T cl=ln(1+clm*diff/va)/clm;
    // Keep the unclipped core continuous. Add a correction on boxes meeting the cut.
    if(test_dc){
        require(diff.v.lo>dec(1e-10).hi,"DC CLM");
        for(B cut:{c.pscbe1*c.lit/34,c.beta0/34})
            require(!(diff.v-cut).has0(),"DC high field");
    }
    B clfix=0;
    if(diff.v.lo<=dec(1e-10).hi)
        clfix=hull(B(0),ln(1+large/va.v)/large-ln(1+clm.v*B(0,dec(1e-10).hi)/va.v)/clm.v);
    T dibl=sq(w)*pv/((w+bulk*sat)*c.out*(1+c.pdiblcb*b));
    T dits=(1+(1+c.pditsl*c.L)*ex(c.pditsd*d))*pocket/c.pdits;
    T base=ds*gl*(1+diff/dibl)*(1+diff/dits);
    T main=tight(base*(1+cl));
    B fix=base.v*clfix;
    auto tail=[&](B arg,B floor){
        if(diff.v.hi<(arg/34).lo)return floor;
        B e=ex(-arg/meet(diff.v,B((arg/34).lo,diff.v.hi)));
        return diff.v.lo>(arg/34).hi?e:hull(floor,e);
    };
    B idfix=fix+(main.v+fix)*diff.v*(c.pscbe2/c.L)*tail(c.pscbe1*c.lit,inv(large));
    B sub=reverse?B(0):(main.v+fix)*diff.v*(c.alpha0/c.L+c.alpha1)*tail(c.beta0,tiny);
    T psi=tight(u0+drop-u);
    require(psi.v.lo>0,"oxide branch");
    B vox=u.v+c.k1*(root(.25*sq(c.k1)+psi.v)-.5*c.k1);
    B ig=c.pre*c.L*(gate.v+body.v)*thermal*ln(1+checkedExp((g.v-c.shift)/thermal))*
         clipExp(c.barrier*(c.aigc-c.bigc*vox)*(1+c.cigc*vox));
    // Integral identities for the two tunnel fractions:
    // 1-(1+d)exp(-d)=int_0^d t exp(-t) dt
    // exp(-d)-1+d=int_0^d (d-t) exp(-t) dt.
    B dd=ds.v,ed=ex(-dd),dd2=sq(dd);
    B num=reverse?ed-1+dd:1-(1+dd)*ed;
    B igd=ig*(meet(num,.5*dd2*hull(ed,B(1)))+dec(.0001))/(dd2+dec(.0002));
    B igsum=ig*(dd*(1-ed)+dec(.0002))/(dd2+dec(.0002));
    auto tunnel=[&](B y){
        B ee=root(sq(y-c.edge)+dec(.0001));
        return c.pre*c.lint*y*ee*clipExp(c.barrier*(c.aigsd-c.bigsd*ee)*(1+c.cigsd*ee));
    };
    B leak=tunnel(gd.v);
    auto soft=[](B val,B n){
        B arg=val/(thermal*n);
        B r=n*thermal*ln(1+clipExp(arg));
        return arg.hi<=34?r:arg.lo>34?val:hull(r,val);
    };
    B ba=-dec(7.45669e11)*c.toxe, acc=drop.v;
    B igb=dec(4.97232e-7)*c.W*c.L/sq(c.toxe)*gate.v*
      (soft(-u0.v,c.nigbacc)*clipExp(ba*(c.aigbacc-c.bigbacc*acc)*(1+c.cigbacc*acc))+
       dec(.75610)*soft(vox-c.eigbinv,c.nigbinv)*clipExp(ba*dec(1.31724)*(c.aigbinv-c.bigbinv*vox)*(1+c.cigbinv*vox)));
    B fg=leak+tunnel(gate.v)+igsum+igb;
    // Physical S and B coincide even in reverse mode, so GISL=0.
    B fieldG=(x.v-depleted(gate,c).v-c.egidl)/(3*c.toxe), gidl=0;
    if(test_dc)require(!(fieldG-c.bgidl/100).has0(),"DC GIDL");
    if(fieldG.hi>=0){
        B factor=dec(3.720075976e-44),cut=c.bgidl/100;
        if(fieldG.hi>=cut.lo){
            B e=ex(-c.bgidl/B(max(fieldG.lo,cut.lo),fieldG.hi));
            factor=fieldG.lo>cut.hi?e:hull(factor,e);
        }
        gidl=c.width*c.agidl*B(max(0.,fieldG.lo),fieldG.hi)*factor*bodyRatio(x.v,c.cgidl);
    }
    require(x.v.lo>-.2,"diode");
    B rest=(reverse?-idfix:idfix)+sub+gidl+c.is*(1-clipExp(-x.v/thermal))-igd-leak;
    return {1e15*q,1e15*qg,1000*(reverse?-main:main),1000*rest,1000*fg};
}
inline Result at(const Device& c,B x,B g,bool rev,B reg=0){
    return mos(c,{x,1,0,x.mid()},{g,0,1,g.mid()},rev,reg);
}
