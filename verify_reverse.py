"""Verify the fixed-particle part of the seventh-cut theorem.

Run with assertions enabled. The companion files verify_uniform7.py,
verify_20.py and verify_finite.py must be importable.
"""
from pathlib import Path
import gzip
import json
from reverse_channels import recover
from reverse_tests import partition, scalarpoly, kernel_check, finite_check, interval_system
from verify_arc import verify_intervals, rank_interval

if not __debug__:
    raise RuntimeError("Enable assertions.")

HERE=Path(__file__).resolve().parent

def read(name):
    return json.loads(gzip.decompress((HERE/name).read_bytes()))

def verify():
    config=read('reverse-map.json.gz')
    certificates=read('reverse-dual.json.gz')
    blocks=[[],[]]
    for c in (2,0,-1):
        print('recovering',c,flush=True)
        labels,raw=recover(c,config)
        parts=partition(c,labels,raw,config['maps'][str(c)])
        for B,P in zip(blocks,parts):B.extend(P)
    assert [len(b)for b in blocks]==[173,112]
    tests=[[(0,scalarpoly(k))]+blocks[int(k==2)]for k in (0,1,2)]
    kernel_check(tests[2])
    print('paired polynomial and 110-variable kernel checked',flush=True)
    finite=certificates['finite']
    assert [(x['kind'],x['u'])for x in finite]==[(k,u)for k in range(3)for u in range(10,50)]
    for rec in finite:
        finite_check(tests[rec['kind']],rec)
    print('120 finite dual certificates checked',flush=True)
    for k in (1,2):
        models=[(0,scalarpoly(k,True))]+blocks[k-1]
        R,m,N,sizes=interval_system(models,config['models'][k-1],k)
        assert (len(R),m)==[(838,144),(435,109)][k-1]
        total=rank_interval(R,m,N)
        print('model',k,'Gram coefficients',total,flush=True)
        count=verify_intervals(R,m,N,sizes,certificates['arcs'][k-1])
        print('model',k,'intervals',count,flush=True)
    print('All bidirectional tests passed.')

if __name__=='__main__':
    verify()

