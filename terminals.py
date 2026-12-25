"""Separate four-source DC and two-column AC measurements against ngspice."""
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory
import math, re, random, sys, os, shutil
from support import guard, launch, compile_into, spice

fields='D G S B vth vdsat igidl igisl igb igcd igcs vgsteff vdseff igs igd isub id ibd Cdd Cgd Cdg Cgg'.split()

def instrument(tmp,mutate):
    src=Path('device.h').read_text()
    if mutate:
        expr='*bodyRatio(x.v,c.cgidl)'
        if src.count(expr)!=1: raise ValueError('mutation site')
        src=src.replace(expr,'')
    marker='    return {1e15*q,'
    if src.count(marker)!=1: raise ValueError('probe site')
    # Measure intermediate expressions without changing either terminal law.
    extra="""    B ch=main.v+idfix, imp=(main.v+fix)*diff.v*(c.alpha0/c.L+c.alpha1)*tail(c.beta0,tiny);
    B jd=c.is*(1-clipExp(-x.v/thermal));
    B srcI=(reverse?ch+imp:-ch)-tunnel(gate.v)-(igsum-igd);
    B bodyI=-igb-imp-gidl-jd;
    for(B a:{(reverse?-main.v:main.v)+rest,fg,srcI,bodyI,
        threshold.v,sat.v,gidl,B(0),igb,reverse?igsum-igd:igd,
        reverse?igd:igsum-igd,u.v,ds.v,tunnel(gate.v),leak,imp,ch,-jd,
        q.x*1e15,qg.x*1e15,q.g*1e15,qg.g*1e15})
        printf("%.17g ",a.mid());
    puts("");
"""
    (tmp/'probe.h').write_text(src.replace(marker,extra+marker))
    (tmp/'p.cpp').write_text('''#include "probe.h"
#include "guard.h"
int main(){
    int s,t;double x,g;
    while(scanf("%d%lf%lf%d",&s,&x,&g,&t)==4){
        guard();Device dev(s==1);if(t)dev.egidl=dec(-.5);at(dev,x,g,x<0,dec(1e-20));
    }
}''')
    compile_into(tmp/'p.cpp',tmp/'probe')

def measure(tmp,s,x,g,stress):
    op=' '.join('@m0['+k+']' for k in fields[4:-4])
    deck=f"""Source-current diagnostic
.include {'stress.inc' if stress else 'models.inc'}
Vd d 0 {s*x} AC 1
Vg g 0 {s*g} AC 0
Vs s 0 0
Vb b 0 0
M0 d g s b {'down' if s==1 else 'up'} W=1u L=45n AD=1e-13 AS=1e-13 PD=1.3u PS=1.3u
.temp 27
.options reltol=1e-10 abstol=1e-17 vntol=1e-13 gmin=1e-20
.control
set numdgt=18
op
print i(vd) i(vg) i(vs) i(vb) {op}
ac lin 1 1e6 1e6
print i(vd) i(vg)
alter @vd[acmag]=0
alter @vg[acmag]=1
ac lin 1 1e6 1e6
print i(vd) i(vg)
quit
.endc
.end
"""
    out=spice(tmp,deck)
    lines=re.findall(r'^(i\(v.\)|@m0\[\w+\]) = (.+)$',out,re.M)
    if [k for k,v in lines]!=['i(v'+k+')' for k in 'dgsb']+op.split()+['i(vd)','i(vg)']*2:
        raise RuntimeError(out)
    return [(-s if i<4 else 1)*float(v) if ',' not in v else
            -float(v.split(',')[1])*1e9/(2*math.pi) for i,(k,v) in enumerate(lines)]

def run(tmp,mutate,raw):
    xs=(-.14,-.05,-.001,-1e-8,0.,1e-8,.001,.02,.05,.25,.5,.8,.9,1.,1.12)
    gs=(-.17,-.03,0.,.3,.5,.8,1.,1.15)
    rng=random.Random(41508)
    points=list(product((1,-1),xs,gs))
    if mutate: points=[(1,1.12,-.17),(-1,1.12,-.17)]
    else:
        points+=[(s,rng.uniform(-.145,1.145),rng.uniform(-.175,1.175))
                 for s in (1,-1) for _ in range(40)]
    points=[(*pt,0) for pt in points]
    # Extra diagnostic only. Enable a positive field at the rail so an
    # implementation that divides by x or ignores reverse bias cannot hide.
    if not mutate:
        points.extend(product((1,-1),(-.05,-1e-8,0.,1e-8,1e-5,.001,.01,.05),[0.],[1]))
    model=Path('models.inc').read_text()
    if model.count('egidl=0.8')!=2: raise ValueError('stress settings')
    (tmp/'stress.inc').write_text(model.replace('egidl=0.8','egidl=-0.5').replace('egisl=0.8','egisl=-0.5'))
    shutil.copy('models.inc',tmp)
    instrument(tmp,mutate)
    a=launch([tmp/'probe'],input=''.join('%d %.17g %.17g %d\n'%p for p in points),timeout=30).splitlines()
    if len(a)!=len(points): raise RuntimeError('probe count')
    maxima={}; failures={}; worst={}; active=0
    for pt,line in zip(points,a):
        v=list(map(float,line.split())); m=measure(tmp,*pt)
        if len(v)!=len(fields) or not all(map(math.isfinite,v+m)): raise ValueError(pt)
        active+=int(m[6]>1e-22)
        if raw: print('ROW',*pt,*v,*m,flush=True)
        for k,b,c in zip(fields,v,m):
            err=abs(b-c)
            if k not in maxima or maxima[k]<err: maxima[k]=err; worst[k]=(pt,b,c)
            tol=(5e-11 if k.startswith('C') else 2e-12 if k.startswith('v') else
                 1e-45 if k in ('igidl','igisl') else 2e-20 if k in ('ibd','B') else 1e-20 if k.startswith('i') and k!='id' else 1e-17)
            if err>tol+2e-10*abs(c): failures[k]=failures.get(k,0)+1
    print('points',len(points),'active >1e-22 A',active)
    for k in fields: print(k,'max abs %.8g'%maxima[k],worst[k],'failed',failures.get(k,0))
    if not active: raise ValueError('no leakage coverage')
    if mutate:
        if failures.get('igidl')!=len(points): raise RuntimeError('mutation survived')
        print('REJECT missing 6.3 body multiplier on both polarities')
    elif failures: raise SystemExit('REFUSED '+str(failures))
    else: print('PASS terminal comparison')

if __name__=='__main__':
    os.chdir(Path(__file__).resolve().parent)
    guard()
    print(next(s for s in launch(['ngspice','--version']).splitlines() if 'ngspice-' in s))
    with TemporaryDirectory() as d:
        run(Path(d),'--mutate' in sys.argv,'--rows' in sys.argv)
