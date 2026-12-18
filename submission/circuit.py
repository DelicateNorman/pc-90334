"""Numerical cross-check via the separately downloaded proposal program."""
import sys, json, hashlib, importlib.util
from pathlib import Path
from math import log2
import numpy as np
from scipy.linalg import expm
from check import CASES, X, witness

src = Path(sys.argv[1])
assert hashlib.sha256(src.read_bytes()).hexdigest() == (
    "97cb9855a5172e74f279bc87710865bb0f7a14b2b1627ad2ffa1f82880597012")
spec = importlib.util.spec_from_file_location("cal",src)
cal = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cal)

for name,pars,r,s,order,floor in CASES:
    t = list(map(float,pars.split()))
    if len(t)==4:
        a,b,c,d = t
        V = np.array([[a,0,c,0],[0,a,0,d],[c,0,b,0],[0,d,0,b]])
    else:
        V = cal.channel_output_cov(*t)
    f = np.kron(np.diag([1/float(r),1]),np.diag([1/float(s),1]))
    rho = f@cal.exact_fock_density_block(V)@f
    p = rho.trace().real
    q = [float((u@rho@u).real/p) for u in cal.BELL_VECS]
    for digit in order:
        if digit=='2':
            q = [q[i] for i in [0,3,1,2]]
        S,q = cal.dejmps_exact_16x16_step(q)
        p *= S/2
    rate = p*(1+sum(u*log2(u) for u in q))
    old = max(cal.proj_2qubit_dejmps_rate(V)[0],cal.hashing_lower_bound(V))
    print(name,"baseline %.12f circuit %.12f"%(old,rate))
    assert old < floor/10**9 < rate
    assert abs(rate-float(witness(pars,r,s,order).l)) < 1e-12
    payload = dict(V=V.tolist(),claimed_rate=floor/10**9)
    assert cal.check_candidate_dict(payload)[0]
    assert not cal.check_candidate_dict(dict(payload,claimed_rate=2))[0]
    sample = Path(__file__).with_name(name+".json")
    if "--write" in sys.argv:
        sample.write_text(json.dumps(payload,indent=2)+"\n")
    assert json.loads(sample.read_text())==payload


rng = np.random.default_rng(3108)
U = np.kron(np.eye(2),np.array([[1],[1j]]))/np.sqrt(2)
err,wrong,n,frame_error = 0,0,0,0
for j in range(128):
    G = rng.normal(size=(4,4))
    S = expm(cal.OM2@(G+G.T)*.27)
    V = S@np.diag(np.repeat(rng.uniform(1,2.7,2),2))@S.T
    rho = cal.exact_fock_density_block(V)
    pt = rho.reshape(2,2,2,2).transpose(0,3,2,1).reshape(4,4)
    W = cal.partial_transpose_cov(V)
    M = np.eye(2)-2*U.T@np.linalg.inv(W+np.eye(4))@U.conj()
    block = pt[np.ix_([2,1],[2,1])]/rho[0,0]
    err = max(err,np.max(abs(block-M)))
    wrong = max(wrong,np.max(abs(block-M.conj())))
    nu = cal.symplectic_eigenvalues(W)[0]
    lam,vec = np.linalg.eigh(M)
    assert (nu<1)==(lam[0]<0)
    if nu>=1:
        continue
    n += 1
    # Columns give L^{-1}. Recompute the optimized block by Fock expansion.
    w = np.linalg.eigh(W+1j*nu*cal.OM2)[1][:,0]
    R = np.zeros((4,4))
    for j in [0,2]:
        part = w[j:j+2]
        h = np.stack([part.real,part.imag],axis=1)
        assert np.linalg.det(h) > 0
        R[j:j+2,j:j+2] = h/np.sqrt(np.linalg.det(h))
    vp = cal.partial_transpose_cov(R.T@W@R)
    assert cal.is_physical_cov(vp)[0]
    rf = cal.exact_fock_density_block(vp)
    rt = rf.reshape(2,2,2,2).transpose(0,3,2,1).reshape(4,4)
    deficit = -np.linalg.eigvalsh(rt[np.ix_([2,1],[2,1])]/rf[0,0])[0]
    frame_error = max(frame_error,abs(deficit-(1-nu)/(1+nu)))
    x,y = abs(vec[:,0])
    f = np.diag([1,y,x,x*y])
    t = f@rho@f
    p = t.trace().real
    d = (t[0,0].real+t[3,3].real+2*abs(t[0,3]))/p-1
    E = np.trace(V)/4-1
    assert -lam[0] >= (1-nu)/(4+4*E+nu)
    assert 0 < d <= 1 and p < 2.25*rho[0,0].real
    err = max(err,abs(p*d+lam[0]*rho[0,0]))
print("complex cases 128; NPT",n,"max error %.3g; conjugated control %.3g"%(err,wrong))
print("optimized frames; max error %.3g"%frame_error)
assert frame_error < 1e-11
assert err < 1e-12 and wrong > .1 and 0<n<128

x = float(X.l)
z = 2*x/(1+x*x)
y = 1-x-z
err = 0
for d in [0,1e-6,.01,.1,.3,.55,.8,.99]:
    for a,b,c in [(x,y,z),(1/3,)*3]:
        f = (1+d)/2
        S,q = cal.dejmps_exact_16x16_step([f,(1-f)*a,(1-f)*b,(1-f)*c])
        Sn = (1+(a+(1-a)*d)**2)/2
        dn = d*(1-a+a*d)/Sn
        err = max(err,abs(S-Sn),abs(2*q[0]-1-dn))
        e = np.array(q[1:])/(1-q[0])
        assert min(e) <= x+1e-11 and max(e) >= z-1e-11
        if d==0 and a==x:
            assert np.max(abs(e-[x,y,z])) < 1e-13
print("16 recurrence checks; max error %.3g"%err)
assert err < 1e-12
N = cal.channel_output_cov(.5,.499,.01)
print("N baseline",cal.proj_2qubit_dejmps_rate(N)[0])
assert cal.proj_2qubit_dejmps_rate(N)[0] == 0
