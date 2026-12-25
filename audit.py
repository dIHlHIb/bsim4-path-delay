"""Additional exact tests of scalar bounds and charge regularization."""
from fractions import Fraction as R
from math import factorial
from pathlib import Path
lo,hi=(R(float.fromhex('0x1.62e42fefa39eep-1')),R(float.fromhex('0x1.62e42fefa39f0p-1')))
s=sum(2*R(1,3)**i/i for i in range(1,40,2))
assert lo<s<s+2*R(1,3)**41/41/(1-R(1,9))<hi
assert 2*R('.35')**17/factorial(17)<R('1e-21')
assert 2*R('.18')**27/27/(1-R('.18')**2)<R('1e-20')
assert R('.051')**17/17<R('1e-22')
assert R('1.380621062053e-23')/R('1.60219e-19')==R('8.617087e-5')
assert R('3.9')*R('8.85418e-12')/R('1e-9')*R('990e-9')*R('17.5e-9')*10**15<R('.61')
assert 2*26*R('.61')*R('1e-20')<R('1e-18')
print('Exact series, thermal ratio and regularization checks passed')

from decimal import Decimal
import re
def declarations():
    models=Path('models.inc').read_text().split('.model')[1:]
    assert len(models)==2
    decks=[]
    for model in models:
        rows=re.findall(r'(\w+)=([-+.\deE]+)',model)
        assert len(dict(rows))==len(rows)
        decks.append(dict(rows))
    inputs={}
    for l in Path('params.inc').read_text().splitlines():
        if l.startswith('//'):continue
        key,n,p=re.fullmatch(r'B (\w+)=dec\(nmos\?([^:]+):([^)]+)\);',l).groups()
        assert key not in inputs
        inputs[key]=n,p
        for val,deck in zip((n,p),decks): assert Decimal(val)==Decimal(deck[key]),key
    assert len(inputs)==79
    for deck in decks:
        assert deck['version']=='4.8.0'
        for k in 'gidlmod mobmod rdsmod rbodymod rgatemod xpart rsh dwj cdsc dvt0w etab k3 lpe0 lpeb prwg uc voffl'.split():
            assert Decimal(deck[k])==0,k
        for k in 'permod pigcd diomod cvchargemod igcmod igbmod dvt0'.split():
            assert Decimal(deck[k])==1,k
        assert Decimal(deck['tnom'])==27 and Decimal(deck['capmod'])==2
        assert Decimal(deck['toxe'])-Decimal(deck['toxp'])==Decimal(deck['dtox'])
        for a,b in [('toxe','toxm'),('toxe','toxref'),('mjswd','mjswgd'),
                    ('ckappad','ckappas'),('cgdo','cgso'),('cgdl','cgsl'),
                    ('cgidl','cgisl'),('agidl','agisl'),('bgidl','bgisl'),('egidl','egisl')]:
            assert Decimal(deck[a])==Decimal(deck[b]),a
    print('Matched',len(inputs),'coefficient pairs and fixed switches in the comparison deck')
    return inputs
if __name__=='__main__':declarations()
