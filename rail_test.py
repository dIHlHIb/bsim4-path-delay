"""Check rail enclosures against exact rational endpoint values."""
import random
from fractions import Fraction as F
from pathlib import Path
from support import compile_into, launch

def run(tmp):
    probe=tmp/'rail.cpp'
    probe.write_text('''#include "device.h"
#include "guard.h"
int main(){
  double a,b;
  while(scanf("%lf%lf",&a,&b)==2){
    guard();
    B z=bodyRatio(B(a,b),dec(.0002));
    printf("%.17g %.17g\\n",z.lo,z.hi);
  }
}''')
    compile_into(probe,tmp/'rail')
    v=[0.,5e-324,1e-200,1e-110,1e-105,1e-75,1e-12,1e-8,1e-3,.05,.0002**(1/3),.125]
    v=sorted(set(v+[-x for x in v]))
    boxes=[(a,b) for a in v for b in v if a<=b]
    rng=random.Random(9634)
    boxes.extend(sorted((rng.uniform(-.145,1.14),rng.uniform(-.145,1.14))) for _ in range(400))
    rows=launch([tmp/'rail'],input=''.join('%.17g %.17g\n'%(a,b) for a,b in boxes),timeout=30).splitlines()
    def r(x):
        t=max(F(0),F(x))**3
        return t/(t+F(1,5000))
    if len(rows)!=len(boxes): raise ValueError('incomplete probe')
    for (a,b),row in zip(boxes,rows):
        lo,hi=map(float,row.split())
        if not 0<=lo<=r(a)<=r(b)<=hi<=1 or b<=0 and hi!=0:
            raise ValueError((a,b,lo,hi))
    print('PASS',len(rows),'rational endpoint pairs, including underflow, straddling and negative boxes')
