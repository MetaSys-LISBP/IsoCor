"""Reproducible benchmarks of correction-matrix and template construction.

Run from the repository with, e.g.:

    python validation/benchmark_matrix.py --output timings.csv

Use --reference for the previous direct evaluator (limited by --timeout).
Each case is run in a separate Python process, so caches from another ion
cannot influence the cold timings. The warm timing reuses the same physical
channels with different areas. These synthetic ion formulas are not proposed
analytical methods. Inverse correction and identifiability are not timed.
"""
import argparse
import csv
import json
import os
from pathlib import Path
import subprocess
import sys
import time

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))

FORMULAS = {
    "small": ("C6H12N2O3","C3H6NO"),
    "medium": ("C12H22N2O6","C6H11NO3"),
    "large": ("C30H50N4O10","C15H25N2O5"),
}


def measure(size, resolution, mode, ntracers, backend):
    import numpy as np
    from isocor import GeneralizedMetaboliteCorrector, MetaboliteCorrectorFactory
    parent,frag = FORMULAS[size]
    tracer = {"13C":{"purity":[.01,.99],"natural":True}}
    if ntracers==2:
        tracer["15N"]={"purity":[.01,.99],"natural":True}
    settings=dict(charge=1)
    if resolution=="high":
        settings.update(resolution=1e6,model="constant",reference=200)
    result=dict(formula=parent,fragment=frag if mode!="MS" else "",
                resolution=resolution,acquisition=mode,tracers=ntracers,
                backend=backend,rows=None,states=None,status="ok",
                cold_seconds=None,warm_seconds=None,support=None,max_column_sum=None)
    if backend=="single-tracer":
        opts=dict(tracer_purity=[.01,.99],correct_NA_tracer=True)
        if resolution=="high":
            opts.update(resolution=1e6,mz_of_resolution=200,
                        resolution_formula_code="constant",charge=1)
        m=MetaboliteCorrectorFactory(parent,"13C",**opts)
        f=m.compute_correction_matrix
        rows=[]
    else:
        fdict=None if mode=="MS" else {"F":dict(formula=frag,**settings)}
        m=GeneralizedMetaboliteCorrector(parent,tracer,fdict,precursor=settings)
        rows=list(m.template(mode in ("selected","subset","template")))
        if mode=="subset":
            targets=m.targets()
            chosen={targets[i] for i in np.linspace(0,len(targets)-1,5,dtype=int)}
            rows=[r for r in rows if r["precursor"] in chosen]
        result.update(rows=len(rows),states=len(m.states))
        if backend=="reference":
            f=lambda:m._matrix_reference(rows)
        elif mode=="template":
            f=lambda:m._template_response(rows)
        else:
            f=lambda:m.matrix(rows)
    t=time.perf_counter()
    try:
        A=f()
        result["cold_seconds"]=time.perf_counter()-t
        if mode=="template":
            result["support"]=int(A.sum())
        else:
            result["rows"],result["states"]=A.shape
            result["max_column_sum"]=float(A.sum(axis=0).max())
            if backend=="optimized":
                new_rows=[dict(r,sample="another",area=1) for r in rows]
                t=time.perf_counter(); B=m.matrix(new_rows)
                result["warm_seconds"]=time.perf_counter()-t
                np.testing.assert_array_equal(A,B)
    except (ValueError,MemoryError) as err:
        result.update(status=str(err),cold_seconds=time.perf_counter()-t)
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,help="Optional CSV destination")
    parser.add_argument("--timeout",type=float,default=20.,
                        help="Maximum process time per case, including import")
    parser.add_argument("--reference",action="store_true",help="Also time direct reference")
    parser.add_argument("--worker",nargs=5,help=argparse.SUPPRESS)
    args=parser.parse_args()
    if args.worker:
        s,r,m,n,b=args.worker
        print(json.dumps(measure(s,r,m,int(n),b)))
        return
    cases=[]
    for size in FORMULAS:
        for res in ("low","high"):
            cases += [(size,res,"MS",1,"single-tracer"),(size,res,"MS",1,"optimized")]
            if args.reference:
                cases.append((size,res,"MS",1,"reference"))
            for mode in ("MS","all","selected"):
                cases.append((size,res,mode,2,"optimized"))
                # The direct evaluator is deliberately not allowed to try
                # oversized dense matrices. It is a small-problem reference.
                if args.reference and not (size=="large" and res=="high" and mode=="selected"):
                    cases.append((size,res,mode,2,"reference"))
    cases += [("large","high","subset",2,"optimized"),
              ("large","high","template",2,"optimized")]
    env={**os.environ,"OPENBLAS_NUM_THREADS":"1","OMP_NUM_THREADS":"1"}
    results=[]
    for s,r,m,n,b in cases:
        args_worker=[sys.executable,str(Path(__file__).resolve()),"--worker",s,r,m,str(n),b]
        try:
            stdout=subprocess.check_output(args_worker,env=env,timeout=args.timeout,text=True)
            result=json.loads(stdout)
        except subprocess.TimeoutExpired:
            result=dict(formula=FORMULAS[s][0],fragment=FORMULAS[s][1] if m!="MS" else "",
                        resolution=r,acquisition=m,tracers=n,backend=b,
                        status=f"process timeout ({args.timeout:g} s)")
        print(json.dumps(result),flush=True)
        results.append(result)
    if args.output:
        fields=list(dict.fromkeys(k for row in results for k in row))
        with args.output.open("w",newline="",encoding="utf-8") as stream:
            out=csv.DictWriter(stream,fieldnames=fields)
            out.writeheader();out.writerows(results)


if __name__=="__main__":
    main()
