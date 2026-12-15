"""Regenerate and compare the full matching calculations using the bundled solvers.
No network, writes, global configuration or paths outside this directory are needed.
"""
from pathlib import Path
import subprocess,sys,os,time
here=Path(__file__).resolve().parent
scripts=('certificate.py','frequency_ring.py','full_curvature.py','closed_bridge.py','bl_verify.py','point_match.py')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O, since this package uses asserts.')
    env=os.environ.copy()
    env.update(PYTHONDONTWRITEBYTECODE='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1',PYTHONUTF8='1')
    for key in ['USE_U','USE_Q']:env.pop(key,None)
    t0=time.monotonic()
    for fn in scripts:
        print('Running',fn,flush=True)
        subprocess.run([sys.executable,'-B',str(here/'solver'/fn)],env=env,cwd=here/'solver',check=True)
    print('PASS full matching, elapsed %.2f s'%(time.monotonic()-t0))
