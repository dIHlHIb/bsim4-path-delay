"""Physical gate offsets for the independent path checks."""
import math, random, shutil
from pathlib import Path
from support import spice, guard

cases=[(k,n,w) for k in ('inv','mix') for n in (16,32) for w in (10,30)]

def vectors(k,n,w):
    a=w/1000
    odd=[a if i%2 else -a for i in range(1,n+1) for _ in range(2)]
    ff=[a,-a]*n
    if k=='mix':
        odd+=[a]*11+[-a]*11
        ff+=[-a]+[a]*10+[a]+[-a]*10
    yield 'F',odd
    yield 'S',[-x for x in odd]
    yield 'FF',ff
    yield 'SS',[-x for x in ff]
    rng=random.Random(960083+100*n+w+int(k=='mix'))
    for j in range(12):
        yield 'r'+str(j),[a*(2*rng.random()-1) for _ in odd]

def inputs():
    for case in cases:
        for name,z in vectors(*case):
            yield case,name,z

def line(case,z):
    k,n,w=case
    return ' '.join(map(str,[int(k=='mix'),n,w]+z))+'\n'

def sample_results(output):
    rows=output.splitlines()
    data=list(inputs())
    if len(rows)!=len(data): raise ValueError('missing samples')
    samples={}
    for (case,tag,z),row in zip(data,rows):
        a,b=map(float,row.split())
        if not (math.isfinite(a+b) and abs(a-b)<.02): raise ValueError((case,tag,a,b))
        samples.setdefault(case,{})[tag]=b
    return samples

def transient(tmp,case,z,step=20):
    k,n,w=case
    if len(z)!=2*n+22*(k=='mix') or max(map(abs,z))>w/1000: raise ValueError('offsets')
    stop=110 if n==16 else 210
    out=['Complete path experiment','.include models.inc','Vdd rail 0 1',
         f'Vin v0 0 PWL(0 0 10p 1 {stop}p 1)']
    def fet(idx,pol,d,src,inp):
        gate=f'g{idx}'
        out.append(f'Voff{idx} {gate} {inp} {z[idx]:.17g}')
        model='up' if pol else 'down'
        out.append(f'M{idx} {d} {gate} {src} {src} {model} W=1u L=45n AD=1e-13 AS=1e-13 PD=1.3u PS=1.3u')
    rails=('0','rail')
    for i in range(1,n+1):
        d=f'v{i}'
        out.append(f'C{i} {d} 0 1f')
        special=k=='mix' and i>=n-1
        drive=(i-1)%2
        source=f's{i}'
        for pol in range(2):
            src=source if special and pol==drive else rails[pol]
            fet(2*i-2+pol,pol,d,src,f'v{i-1}')
        if special:
            out.append(f'Cs{i} {source} 0 1f')
            start=2*n+11*(i-n+1)
            fet(start,1-drive,d,rails[1-drive],rails[1-drive])
            for j in range(1,11):
                fet(start+j,drive,source,rails[drive],rails[1-drive])
    out+=['.temp 27','.options method=trap reltol=1e-5 abstol=1e-12 vntol=1e-8 chgtol=1e-17 gmin=1e-15 bypass=0',
          f'.save v(v{n})',f'.tran {step}f {stop}p 0 {step}f','.control','set numdgt=17',
          'run',f'wrdata at{step}.dat v(v{n})','quit','.endc','.end']
    guard()
    (tmp/f'at{step}.dat').unlink(missing_ok=True)
    spice(tmp,'\n'.join(out)+'\n')
    hit=None
    with (tmp/f'at{step}.dat').open() as f:
        for i,r in enumerate(f):
            t,v=map(float,r.split())
            t*=1e12
            if not math.isfinite(t+v): raise ValueError('nonfinite trace')
            if not i:
                if t!=0 or abs(v)>.001: raise ValueError('start')
            elif t<=last: raise ValueError('time order')
            elif hit is None and prev<.5<=v:
                hit=last+(t-last)*(.5-prev)/(v-prev)-5
            last,prev=t,v
    if hit is None or last<stop-.001: raise ValueError('trace ends early')
    return hit

def compare(tmp,samples,bounds):
    shutil.copy('models.inc',tmp)
    worst=0
    for case,tag,z in inputs():
        if tag not in ('F','S','r0','r1','r2'): continue
        d=transient(tmp,case,z)
        r=samples[case][tag]
        which=['box']+([tag] if tag in ('F','S') else [])
        for name in which:
            for lo,hi in bounds[case][name]:
                if not lo<=d<=hi or not lo<=r<=hi: raise ValueError((case,tag,d,r,lo,hi))
        print('SPICE',*case,tag,'%.10f %.10f %.7f'%(d,r,1000*(d-r)),flush=True)
        worst=max(worst,abs(d-r))
    if worst>.001: raise ValueError('excessive transient difference')
    print('PASS 40 paths, maximum difference %.7f fs'%(1000*worst))

if __name__=='__main__':
    for case,tag,z in inputs(): print(line(case,z),end='')
