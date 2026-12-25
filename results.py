"""Read every explicit header and checked binary64 endpoint. Round with integers."""
from fractions import Fraction
from pathlib import Path
import math
from paths import cases

def groups():
    for fine in [False,True]:
        batch={}
        for k,n,w in cases:
            prefix='MIX' if k=='mix' else 'INV'
            if not fine:
                batch['proofs/'+('m' if k=='mix' else '')+f'{n}_{w}']=((k,n,w),'box',prefix)
            if fine and (k!='mix' or w!=10): continue
            for direction,tag in [('fast','F'),('slow','S')]:
                name=f'fine_{n}' if fine else f'{k}_{n}_{w}'
                batch[f'proofs/{name}_{direction}']=((k,n,w),tag,prefix+tag)
        yield batch

def parse(logs):
    if len(logs)!=2: raise ValueError('replay count')
    bounds={c:{k:[] for k in ['box','F','S']} for c in cases}
    for log,group in zip(logs,groups()):
        if 'FAILED' in log or 'REFUSED' in log or 'peak RSS' not in log:
            raise ValueError('incomplete replay')
        for row in log.splitlines():
            if not row.startswith('PASS '): continue
            _,n,w,m,h,a,b,slabs,faces,margin,t,cpu,kind,file=row.split()
            case,tag,expected=group.pop(file)
            if (int(n),int(w),m,h,kind)!=(*case[1:],'40','200',expected):
                raise ValueError('case mismatch')
            if not float(margin)>0 or min(int(slabs),int(faces))<=0: raise ValueError('incomplete proof')
            lo,hi=map(lambda s:Fraction(float(s)),(a,b))
            if not 0<lo<hi<220: raise ValueError('invalid times')
            bounds[case][tag].append((lo,hi))
        if group: raise ValueError('missing certificates')
    return bounds

def rounded(x,n,upper):
    z=x*10**n
    j=math.ceil(z) if upper else math.floor(z)
    return f'{j//10**n}.{j%10**n:0{n}d}'

def summary(bounds,samples):
    for case in cases:
        data=bounds[case]
        a,b=data['box'][0]
        f=data['F'][-1][1]
        s=data['S'][-1][0]
        if s<=f: raise ValueError('no separated witnesses')
        sim=samples[case]
        for tag,t in sim.items():
            if not a<=t<=b: raise ValueError((case,tag,t))
            if tag in data and not all(lo<=t<=hi for lo,hi in data[tag]):
                raise ValueError((case,tag,t,'point'))
        span=max(sim.values())-min(sim.values())
        yield [*map(str,case),rounded(a,5,False),rounded(b,5,True),rounded(f,5,True),
               rounded(s,5,False),rounded(s-f,5,False),rounded((b-a)/(s-f),4,True),
               f'{span:.5f}',f'{float(b-a)/span:.4f}']
