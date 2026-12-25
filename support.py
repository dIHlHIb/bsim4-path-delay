"""Run local checks serially. Child numerical programs also check the stop file."""
import os, shutil, subprocess, time
from pathlib import Path

def guard():
    f=os.environ.get('DELAY_STOP_FILE')
    if (f and Path(f).exists()) or shutil.disk_usage('.').free<4_850_000_000:
        raise SystemExit(75)

def launch(args, **kw):
    guard()
    r=subprocess.run(args,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,**kw)
    if r.returncode:
        print(r.stdout[-2000:],flush=True)
        raise SystemExit(r.returncode)
    return r.stdout

def compile_into(source, target):
    launch([os.getenv('CXX','c++'),'-std=c++17','-O2','-fno-fast-math',
            '-ffp-contract=off','-I.',str(source),'-o',str(target)],timeout=90)

def spice(path,deck):
    guard()
    (path/'test.cir').write_text(deck)
    t=time.monotonic()
    s=launch(['ngspice','-n','-b','test.cir'],cwd=path,timeout=60)
    if any(p in s.lower() for p in ('error','warning','aborted','failed','unrecognized')):
        raise RuntimeError(s[-2500:])
    d=float(os.getenv('DELAY_DUTY','1'))
    if 0<d<1:
        time.sleep(min(2,(time.monotonic()-t)*(1/d-1)))
    return s
