"""Corrige la parte S de E4: el límite de pendiente se impone por proyección, no encogiendo toda la superficie."""
from common import ROOT, pmap
import numpy as np, e1,e4,e5
from bovortex import fields,lattice,policy as pl,transport as tr,evaluation as ev
def job(seed):
    rng=np.random.default_rng([4001,seed]); np_,nm=e1.CFG["cargas"][seed%7]; z,q=fields.random_zeros(rng,np_,nm,sep=.2)
    f=fields.with_amplitude(fields.vortex_phase_field(z,q),fields.random_log_amplitude(rng)); K,L,E=20,lattice.build_lattice(1/25),ev.PolarEvaluator(140,400); m=f(L.z)
    a=[E.cost(f,e4.smoothed_policy(L,m,K,w)) for w in (False,True)]
    b=[]
    for w,ww in ((False,L.weight+1e-6),(True,L.weight*np.abs(m)+1e-6)):
        p=e5.project(L,e5.ls_phase(L,m,w),K,ww); c=np.angle(np.sum(L.weight*m*np.exp(-1j*p.u))); b.append(E.cost(f,pl.Policy(L,p.u+c,K)))
    return a+b
if __name__=='__main__':
    import json
    X=np.array(pmap(job,range(28))); r=json.load(open(ROOT / 'results/e4_suavizado.json'))['filas']; c=np.array([x['cortes'] for x in r])[:,None]
    print('comprobación de semillas', np.abs(X[:,0]-[x['suavizado'] for x in r]).max()); Q=X/c
    print('coste/cortes  [encogido, encogido pond, proyectado, proyectado pond]', np.median(Q,0).round(2), Q.min(0).round(2), Q.max(0).round(2))
