"""Mutate disposable copies and insist on the expected checker reason."""
from pathlib import Path
from support import launch, guard
import subprocess, struct

def tests(work,exe):
    base=Path('proofs/16_10').read_bytes()
    mix=Path('proofs/m16_10').read_bytes()
    ramp=base.index(b'\n')+1
    start=mix.index(b'\n')+1
    point=Path('proofs/inv_16_10_fast').read_bytes()
    slow=Path('proofs/mix_16_30_slow').read_bytes()
    def patch(b,i,z):
        return b[:i]+z+b[i+len(z):]
    def freeze(b,i):
        a,c=struct.unpack_from('<dd',b,i)
        return patch(b,i,struct.pack('<dd',*[(a+c)/2]*2))
    candidates={
        'suffix':(base+b'x','trailing data'),
        'terminal-short':(base[:-1],'control'),
        'bad-header':(b'INV 31 10 40 200\n','circuit'),
        'extra-header':(base.replace(b' 200\n',b' 200 extra\n',1),'format'),
        'unknown-kind':(base.replace(b'INV',b'MIXED',1),'unknown topology or offsets'),
        'negative-grid':(base.replace(b' 40 ',b' -40 ',1),'circuit'),
        'larger-box':(base.replace(b' 10 ',b' 30 ',1),'outgoing face'),
        'ramp-zero':(patch(base,ramp,b'\0'*16),'outgoing face'),
        'ramp-auxiliary':(freeze(base,ramp+16*(32*350+1)),'outgoing face'),
        'internal-start':(freeze(mix,start+16*(34*280+30)),'outgoing face'),
        'internal-final':(freeze(mix,len(mix)-16*(9*3+1)),'phase face'),
        'changed-topology':(mix.replace(b'MIX',b'INV',1),'outgoing face'),
        'point-as-box':(point.replace(b'INVF',b'INV',1),'outgoing face'),
        'changed-sign':(slow.replace(b'MIXS',b'MIXF',1),'outgoing face'),
        'mixed-point-as-box':(slow.replace(b'MIXS',b'MIX',1),'outgoing face'),
        'nan':(patch(base,ramp,struct.pack('<d',float('nan'))),'control'),
        'inverted':(patch(base,ramp,struct.pack('<dd',.25,.1)),'empty interval'),
        'bad-32-range':(Path('proofs/32_10').read_bytes().replace(b' 10 ',b' 30 ',1),'outgoing face'),
    }
    paths=[]
    for name,(content,_) in candidates.items():
        guard()
        f=work/name
        f.write_bytes(content)
        paths.append(f)
    guard()
    run=subprocess.run([exe,*paths],text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=1120)
    raw=run.stdout.splitlines()
    if run.returncode!=1 or any(r.startswith(('REFUSED','PASS ')) for r in raw):
        raise RuntimeError(run.stdout[-3500:])
    got=[r for r in raw if r.startswith('FAILED ')]
    want=[f'FAILED {work/name} {reason}' for name,(_,reason) in candidates.items()]
    if got!=want:
        raise ValueError((got,want))
    for name,(_,reason) in candidates.items():
        print('REJECT',name,reason)
    print('PASS',len(want),'refusal tests')
