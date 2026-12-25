"""Local replay. The certificate checks never consume simulator output."""
from pathlib import Path
from tempfile import TemporaryDirectory
from argparse import ArgumentParser
import os, sys, time
import damage, rail_test
from support import guard, launch, compile_into
from results import groups, parse, summary
from paths import inputs, line, sample_results, compare

def main():
    opts=ArgumentParser(description=__doc__)
    opts.add_argument('--spice',action='store_true',help='also run the independent ngspice checks and mutation')
    args=opts.parse_args()
    os.chdir(Path(__file__).resolve().parent)
    guard()
    print(launch([sys.executable,'-B','-E','audit.py'],timeout=20),end='',flush=True)
    with TemporaryDirectory() as d:
        tmp=Path(d)
        logs=[]
        for name,batch in zip(('check','finecheck'),groups()):
            exe=tmp/name
            compile_into(name+'.cpp',exe)
            print('Rebuilding device grids for',name,flush=True)
            out=launch([exe,*batch],timeout=1120)
            logs.append(out)
            for r in out.splitlines():
                if r.startswith(('PASS ','setup ','peak RSS ','verified ')): print(r,flush=True)
        bounds=parse(logs)
        damage.tests(tmp,tmp/'check')
        rail_test.run(tmp)
        compile_into('testaffine.cpp',tmp/'testaffine')
        print(launch([tmp/'testaffine'],timeout=1120).splitlines()[-1],flush=True)
        compile_into('simulate.cpp',tmp/'simulate')
        sample_input=''.join(line(c,z) for c,tag,z in inputs())
        samples=sample_results(launch([tmp/'simulate'],input=sample_input,timeout=1120))
        print('path N mV lower upper F_upper S_lower spread_lower cap sample_span width/sample')
        for row in summary(bounds,samples): print(*row,flush=True)
        if args.spice:
            import terminals
            print(next(r for r in launch(['ngspice','--version']).splitlines() if 'ngspice-' in r))
            for mutate in (False,True):
                with TemporaryDirectory() as folder:
                    terminals.run(Path(folder),mutate,False)
            compare(tmp,samples,bounds)
    print('PASS complete replay')

if __name__=='__main__': main()
