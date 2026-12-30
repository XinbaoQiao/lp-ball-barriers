"""Static hydraulic diagnostic for the paper. Python 3.11+ and NumPy.

python hydraulics.py --output results.json
Use --inputs DIR to read FOS.inp, HAN.inp and NYT.inp locally.
Without it, read the three pinned public files into memory from GitHub.
No EPANET executable, low-flow linearization, or field observations are used.
"""
import os
for var in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS",
            "BLIS_NUM_THREADS","VECLIB_MAXIMUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[var] = "1"
import argparse, csv, hashlib, json, math, platform, random, sys, time
from pathlib import Path
from urllib.request import urlopen
import numpy as np

UPSTREAM = ("https://raw.githubusercontent.com/KIOS-Research/"
            "EPANET-Benchmarks/aaa7346607f080ecea7fae834944739b3385ba32/")
FILES = {
    "FOS": ("asce-tf-wdst/Fosspoly1/foss_poly_1.inp",
            "de69a9741eda582fe96bc33858caa78b205f5ff2b12ea1527434378e4f50e01e"),
    "HAN": ("asce-tf-wdst/Hanoi/Hanoi.inp",
            "941a08e1d9d2a698eb74e482a37df794affd059e3e0f462c8b3c77ba5f0fbe9c"),
    "NYT": ("collect-epanet-inp/nytun.inp",
            "6b302e22613f7ad4682549ddd0540004a9c001236e4cfa3e6eab6edd1b4ef231"),
}
P = 2.852
FT = 0.3048
CFS = FT**3
METHODS = ("cycle","resistance","nodal","one","pairs","shuffle")
TOL = 1e-8
LIMIT = 80
BATCHES, INNER = 31, 10

def data(case, folder):
    name, digest = FILES[case]
    if folder is not None:
        payload = (folder / (case + ".inp")).read_bytes()
    else:
        with urlopen(UPSTREAM + name, timeout=30) as stream:
            payload = stream.read(100000)
    if hashlib.sha256(payload).hexdigest() != digest:
        raise ValueError("Wrong file or line endings for " + case)
    return payload

def parse(payload):
    parts = {}
    for line in payload.decode("ascii").splitlines():
        row = line.partition(";")[0].split()
        if not row:
            continue
        if row[0].startswith("["):
            rows = parts.setdefault(row[0].strip("[]").upper(), [])
        else:
            rows.append(row)
    for key in ("PUMPS","VALVES","TANKS","DEMANDS","EMITTERS","CONTROLS",
                "STATUS","RULES","PATTERNS"):
        assert not parts.get(key)
    opts = {" ".join(row[:-1]).upper(): row[-1] for row in parts["OPTIONS"]}
    assert opts["HEADLOSS"] == "H-W" and opts["UNITS"] in ("CFS","LPS")
    assert float(opts["DEMAND MULTIPLIER"]) == 1
    assert parts["TIMES"][0][1] in ("0","0:00")
    us = opts["UNITS"] == "CFS"
    height, flow, diameter = (FT,CFS,FT/12) if us else (1,0.001,0.001)
    (source,) = parts["RESERVOIRS"]
    head = float(source[1])*height
    nodes = parts["JUNCTIONS"]
    index = {v[0]: i for i,v in enumerate(nodes)}
    demands = np.array([float(v[2])*flow for v in nodes])
    elev = np.array([float(v[1])*height for v in nodes])
    links = parts["PIPES"]
    n, m = len(nodes), len(links)
    index[source[0]] = n
    B = np.zeros((n+1,m))
    R = np.empty(m)
    edges = []
    # Consistent US coefficient throughout. Both inputs and outputs in SI.
    const = 4.727 * FT**4.871 / CFS**1.852
    for j,row in enumerate(links):
        _,a,b,length,width,rough,minor,status = row[:8]
        assert float(minor)==0 and status.upper()=="OPEN"
        i,k = index[a],index[b]
        B[i,j], B[k,j] = -1,1
        L,D,C = float(length)*height,float(width)*diameter,float(rough)
        assert min(L,D,C)>0
        R[j] = const*L/(C**1.852 * D**4.871)
        edges.append((i,k,L,D,C))
    return B[:-1],demands,R,head,elev,edges

def record(log, stage, k, q, r, norm):
    if log is not None:
        log.append([stage,k,float(r @ (abs(q)**P) / P),float(norm)])

def cycle(q, Z, r, groups, log):
    # q is feasible. Columns of Z span all conservation-preserving changes.
    # A pair costs (sum w_i q_i^2)^(P/2)/P, w_i = r_i^(2/P).
    if groups is not None:
        idx = np.arange(0,len(q),2)
        w = r[groups]**(2/P)
        C = Z[groups]
    else:
        C = Z
    for k in range(LIMIT+1):
        if groups is None:
            d = r * abs(q)**(P-2)
            grad = d*q
            rhs = Z.T @ grad
        else:
            u = q[groups]
            wu = w*u
            s = np.add.reduceat(wu*u,idx)
            a = s**((P-2)/2)
            d = w*np.repeat(a,2)[:len(q)]
            grad = d*u
            rhs = C.T @ grad
        err = np.linalg.norm(rhs)
        record(log,"pairs" if groups is not None else "exact",k,q,r,err)
        if err < TOL:
            return q,k
        if k == LIMIT:
            break
        if groups is None:
            H = (P-1) * (C.T @ (d[:,None]*C))
        else:
            W = np.add.reduceat(wu[:,None]*C,idx,axis=0)
            H = C.T @ (d[:,None]*C)
            H += (P-2) * (W.T @ ((a/np.maximum(s,1e-200))[:,None]*W))
        dz = np.linalg.solve(H,rhs)
        change = Z @ dz
        old = float(grad @ (q if groups is None else u))/P
        decrease = float(rhs @ dz)
        step = 1.
        for _ in range(45):
            trial = q - step*change
            if groups is None:
                value = r @ (abs(trial)**P) / P
            else:
                value = np.sum(np.add.reduceat(w*trial[groups]**2,idx)**(P/2))/P
            if value <= old - 1e-4*step*decrease + 5e-15*abs(old):
                q = trial
                break
            step *= .5
        else:
            raise ArithmeticError("line search")
    raise ArithmeticError("cycle iteration limit")

def nodal(B,b,r,log):
    # Standard Schur complement of the full Newton equations. This is an
    # independent implementation of the nodal equations, not the EPANET engine.
    q = B.T @ np.linalg.solve(B@B.T,b)
    lam = np.zeros(len(b))
    for k in range(LIMIT+1):
        d = r*abs(q)**(P-2)
        g = d*q
        err = np.linalg.norm(g - B.T@lam)
        record(log,"nodal",k,q,r,err)
        if err < TOL and np.max(abs(b-B@q)) < 1e-10:
            return q,lam,k
        if k==LIMIT:
            break
        inv = 1/np.maximum((P-1)*d,1e-10)
        lam = np.linalg.solve((B*inv)@B.T, b-B@(q-inv*g))
        q = q + inv*(B.T@lam-g)
    raise ArithmeticError("nodal iteration limit")

def run(payload,method,log=None):
    B,b,r,h,_,_ = parse(payload)
    if method=="nodal":
        q,lam,k = nodal(B,b,r,log)
        return q,lam,None,None,0,k
    n = len(b)
    U,T = np.linalg.qr(B.T,mode="complete")
    V,Z,T = U[:,:n],U[:,n:],T[:n]
    q = V @ np.linalg.solve(T.T,b)
    if method!="cycle":
        weights = r if method=="resistance" else r**(2/P)
        q = q - Z @ np.linalg.solve(Z.T@(weights[:,None]*Z),Z.T@(weights*q))
    j = 0
    if method in ("pairs","shuffle"):
        perm = np.arange(len(q))
        if method=="shuffle":
            np.random.default_rng(31415).shuffle(perm)
        q,j = cycle(q,Z,r,perm,log)
    start = start_lam = None
    if log is not None:
        start = q.copy()
        start_lam = np.linalg.solve(T,V.T@(r*abs(q)**(P-2)*q))
    q,k = cycle(q,Z,r,None,log)
    lam = np.linalg.solve(T,V.T@(r*abs(q)**(P-2)*q))
    return q,lam,start,start_lam,j,k

def audit(payload,q,lam):
    # Reconstruct conservation and physical losses pipe by pipe in US units.
    # A signed multiplier is the drop from the source, whose multiplier is 0.
    B,b,r,H,elev,edges = parse(payload)
    net = [0.]*(len(b)+1)
    potential = list(lam)+[0.]
    residual, cost, conjugate = [], [], []
    for (i,k,L,D,C),f in zip(edges,q.tolist(),strict=True):
        net[i]-=f
        net[k]+=f
        R = 4.727*(L/FT)/(C**1.852 * (D/FT)**4.871)
        loss = math.copysign(FT*R*(abs(f)/CFS)**1.852,f)
        diff = potential[k]-potential[i]
        residual.append(abs(loss-diff))
        cost.append(f*loss/P)
        exponent = P/(P-1)
        conjugate.append(abs(diff)**exponent /
                         (exponent*(FT*R/CFS**1.852)**(exponent-1)))
    mass = max(abs(x-y) for x,y in zip(net,b.tolist()+[-sum(b)],strict=True))
    primal = math.fsum(cost)
    dual = float(b@lam)-math.fsum(conjugate)
    rel = abs(primal-dual)/abs(primal)
    return dict(mass_m3s=float(mass),pipe_m=max(residual),energy=primal,dual=dual,
                relative_gap=rel,min_pressure_head_m=float(min(H-lam-elev)),
                accepted=bool(mass<=1e-9 and max(residual)<=1e-6 and rel<=1e-8))

def benchmark(case,payload):
    B,b,r,h,elev,edges = parse(payload)
    out = dict(nodes=len(b),pipes=len(r),cycles=len(r)-len(b),methods={})
    methods = out["methods"]
    for name in METHODS:
        result = methods[name] = dict(history=[],samples_ms=[])
        try:
            q,lam,q0,l0,j,k = run(payload,name,result["history"])
            result.update(final=audit(payload,q,lam),q=q.tolist(),drop=lam.tolist(),
                          group_steps=j,original_steps=k)
            if q0 is not None:
                result["start"] = audit(payload,q0,l0)
                result["start"]["relative_cost_excess"] = (
                    result["start"]["energy"]/result["final"]["energy"]-1)
                result["start"]["head_error_m"] = float(max(abs(lam-l0)))
            for _ in range(2):
                run(payload,name)
        except (ArithmeticError,ValueError,np.linalg.LinAlgError) as exc:
            result["failure"] = str(exc)
    rng = random.Random(427)
    out["order"] = []
    for repeat in range(BATCHES):
        order = list(METHODS)
        rng.shuffle(order)
        out["order"].append(order)
        for name in order:
            result = methods[name]
            if "failure" in result:
                continue
            try:
                start = time.perf_counter_ns()
                for _ in range(INNER):
                    q,lam,_,_,_,_ = run(payload,name)
                elapsed = (time.perf_counter_ns()-start)/INNER/1e6
                if not np.array_equal(q,result["q"]) or not np.array_equal(lam,result["drop"]):
                    raise ArithmeticError("non-deterministic solution")
                result["samples_ms"].append(elapsed)
            except (ArithmeticError,ValueError,np.linalg.LinAlgError) as exc:
                result["failure"] = str(exc)
    ok = [m for m in METHODS if "failure" not in methods[m]
          and methods[m]["final"]["accepted"]]
    for m in ok:
        methods[m]["median_ms"] = float(np.median(methods[m]["samples_ms"]))
    controls = [m for m in METHODS[:3] if m in ok]
    if controls:
        best = min(controls,key=lambda m:methods[m]["median_ms"])
        out["best_control"] = best
        base = methods[best]
        for m in ok:
            v = methods[m]
            ratio = np.divide(base["samples_ms"],v["samples_ms"])
            v["paired_speed_p10_median_p90"] = np.quantile(ratio,[.1,.5,.9]).tolist()
            v["paired_wins"] = int(sum(ratio>1))
            v["max_head_vs_control_m"] = float(max(abs(np.subtract(base["drop"],v["drop"]))))
    return out

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--inputs",type=Path)
    ap.add_argument("--output",type=Path)
    args = ap.parse_args()
    report = dict(python=platform.python_version(),numpy=np.__version__,
                  platform=platform.system(),arch=platform.machine(),
                  code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                  input_sha256={k:v[1] for k,v in FILES.items()},batches=BATCHES,
                  calls_per_batch=INNER,cases={})
    for case in FILES:
        report["cases"][case] = benchmark(case,data(case,args.inputs))
    if args.output:
        with args.output.open("x",encoding="utf8") as dst:
            json.dump(report,dst,allow_nan=False,indent=2)
    writer = csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow(["network","method","status","initial_pipe_m","initial_energy_excess",
                     "warm_steps","correct_steps","median_ms","speed_p10","speed_median",
                     "speed_p90","wins","mass_m3s","pipe_m","relative_gap","max_head_vs_control_m"])
    for case,v in report["cases"].items():
        for name,row in v["methods"].items():
            initial,final = row.get("start",{}),row.get("final",{})
            writer.writerow([case,name,row.get("failure","passed" if final.get("accepted") else "failed"),
                initial.get("pipe_m"),initial.get("relative_cost_excess"),
                row.get("group_steps"),row.get("original_steps"),row.get("median_ms"),
                *row.get("paired_speed_p10_median_p90",[""]*3),row.get("paired_wins"),
                final.get("mass_m3s"),final.get("pipe_m"),final.get("relative_gap"),
                row.get("max_head_vs_control_m")])
if __name__=="__main__":
    main()
