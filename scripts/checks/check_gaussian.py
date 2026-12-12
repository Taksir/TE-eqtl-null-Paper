"""Post hoc stress tests of v2. Run with Python, NumPy and SciPy inside this checkout.

Only synthetic inputs. The performance target is the unconditional mean at fixed
thresholds, averaged over fresh Gaussian expression, NOT the BH count and NOT
the permutation mean conditional on one expression matrix. The spherical probe
separately isolates denominator integration with an exact marginal numerator.
"""
import os
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[v] = "1"
from pathlib import Path
import csv
import sys
import numpy as np
from scipy import special
import scipy
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT/'results'/'stage4'
OUT.mkdir(exist_ok=True)
sys.path.insert(0, str(ROOT/'src'))
import nullmodel as nm
import nullmodel_v2 as v2

PVAL = np.array([1e-6, 1e-8, 5e-10])
DESIGNS = [(87,1),(87,11),(87,24),(87,28),(358,28),(358,43),(445,48)]
REPS, M, L, G = 8, 6, 96, 1000

def write(name, data):
    with (OUT/name).open('w',newline='',encoding='utf-8') as f:
        w = csv.DictWriter(f,delimiter='\t',fieldnames=list(data[0]))
        w.writeheader()
        w.writerows(data)

def sphere(n,q):
    # Centred unit vectors have d=n-1 coordinates. Squared numerator is
    # Beta(1/2,(d-1)/2). The true squared correlation after projecting away
    # q directions is Beta(1/2,(d-q-1)/2). Here B2=A=1 and there is one stratum.
    d=n-1
    rc2 = special.betainccinv(.5,(d-q-1)/2,PVAL)
    # Independent check by integrating the exact residual fraction U of
    # the d-1 directions orthogonal to y. D^2=S^2+(1-S^2)U.
    x,w = special.roots_jacobi(64,q/2-1,(d-q-1)/2-1)
    u = (x+1)/2
    threshold = rc2[:,None]*u/(1-rc2[:,None]+rc2[:,None]*u)
    ref = special.betaincc(.5,(d-1)/2,threshold) @ (w/w.sum())
    assert np.allclose(ref/PVAL,1.,rtol=1e-8,atol=1e-8)
    # Gaussian variance of the projection used by v2 is 2q/d^2.
    # The spherical variance is (2q/d^2)*(d-q)/(d+2).
    x,w = v2.gh_nodes(5)
    D2 = np.maximum(1-q/d + np.sqrt(2*q)/d*x,1e-6*(1-q/d))
    up,dn = v2.dependent_thresholds(np.sqrt(rc2), D2[None,:],np.array([0.]),
                np.array([1/d]),np.array([1.]),np.array([q/d]))
    assert np.allclose(up,-dn)
    approx = special.betaincc(.5,(d-1)/2,np.clip(up.reshape(-1,5)**2,0,1)) @ w
    return ref/PVAL, approx/PVAL

def run(n,q,i):
    # Paired designs within n: reuse expression, dosages and leading covariates.
    rng=np.random.default_rng(826000+100*n+i)
    Z = rng.normal(size=(n,48))
    C = np.column_stack((np.ones(n), Z[:,:q]))
    Q = np.linalg.qr(C)[0]
    Y = rng.normal(size=(G,n))
    Y -= (Y@Q)@Q.T
    Y /= np.linalg.norm(Y,axis=1)[:,None]
    F = rng.uniform(.05,.50,4*L)
    raw = rng.binomial(2,F[:,None],size=(4*L,n)).astype(float)
    freq=raw.mean(axis=1)/2
    X=raw[np.minimum(freq,1-freq)>=.05][:L]
    assert X.shape==(L,n)
    d = dict(Graw=X,Yu=Y,C=C,pop=np.repeat("A",n),pops=["A"],
             strata=[slice(0,n)],df=n-2-q,n=n,extra=None)
    mask=nm.TransMask(["1"]*L,np.zeros(L),["2"]*G,np.zeros(G),np.zeros(G))
    z=v2.mean_v2(d, mask, M=M, seed=97000+i, verbose=False)
    assert z["N"]==L*G and z["n_nonfinite"]==0
    # Use only actual grid points. 5e-10 is for the analytic probe only.
    result=[]
    for p in PVAL[:2]:
        k=np.argmin(abs(z["grid"]-p))
        assert abs(z["grid"][k]/p-1)<1e-12
        result.append(float(z["lam"][:,k].sum()/(L*G*p)))
    return result

def main():
    print("Python",sys.version.split()[0],"NumPy",np.__version__,"SciPy",scipy.__version__)
    summary, detail=[],[]
    for n,q in DESIGNS:
        exact,approx = sphere(n,q)
        ratios = []
        for i in range(REPS):
            r = run(n,q,i)
            ratios.append(r)
            detail.append(dict(n=n,q=q,rep=i,seed=826000+100*n+i,M=M,loci=L,genes=G,
                           v2_over_Np_1e6=r[0],v2_over_Np_1e8=r[1]))
        ratios=np.array(ratios)
        for j,p in enumerate(PVAL):
            a=ratios[:,j] if j<2 else None
            summary.append(dict(n=n,q=q,df=n-q-2,p=p,exact_sphere_over_p=exact[j],
                v2_denominator_exact_numerator_over_p=approx[j],
                v2_mean_over_Np=a.mean() if a is not None else '',
                replicate_SE=a.std(ddof=1)/np.sqrt(REPS) if a is not None else '',
                min_ratio=a.min() if a is not None else '',max_ratio=a.max() if a is not None else ''))
        print(n,q,'sphere approx / truth',approx,'v2 mean / Np',ratios.mean(0),flush=True)
    write("gaussian_replicates.tsv",detail)
    write("gaussian_check.tsv",summary)
if __name__=="__main__":
    main()
