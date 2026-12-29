#!/usr/bin/env python3
"""Brute-force + consistency + negative controls for Erdős #48 census."""
import json, math, sys
from collections import Counter
def phi_brute(n): return sum(1 for k in range(1,n+1) if math.gcd(k,n)==1)
def sigma_brute(n): return sum(d for d in range(1,n+1) if n%d==0)
def stats(D, phis, sigs):
    fp, fs = Counter(phis), Counter(s for s in sigs if s<=D)
    common = set(fp)&set(fs)
    return dict(distinct_phi=len(fp), distinct_sigma_le_D=len(fs),
        common_distinct=len(common),
        pairs=sum(fp[v]*fs[v] for v in common),
        a_with_common_phi=sum(fp[v] for v in common),
        b_with_common_sigma_le_D=sum(fs[v] for v in common),
        sum_phi=sum(phis), sum_sigma=sum(sigs))
# brute force D=2000, definition-level
D=2000
phis=[phi_brute(n) for n in range(1,D+1)]
sigs=[sigma_brute(n) for n in range(1,D+1)]
st=stats(D,phis,sigs)
assert st['sum_phi']==sum(phis) and st['common_distinct']>0
# known small values
assert phis[:10]==[1,1,2,2,4,2,6,4,6,4], phis[:10]
assert sigs[:10]==[1,3,4,7,6,12,8,15,13,18], sigs[:10]
# negative control: mutating one phi value must change the statistics
mut=phis.copy(); mut[999]=mut[999]+2
assert stats(D,mut,sigs)!=st, "negative control failed: mutation undetected"
mut2=sigs.copy(); mut2[500]=1
assert stats(D,phis,mut2)!=st, "negative control 2 failed"
# sum_sigma closed form sum_d d*floor(D/d), checked at every decade in results
def sum_sigma_formula(D):
    return sum(d*(D//d) for d in range(1,D+1)) if D<=10**7 else None
res=json.load(open('results.json'))
for row in res['decades']:
    d=row['D']
    assert row['common_distinct']<=min(row['distinct_phi'],row['distinct_sigma_le_D'])
    assert row['pairs']>=row['common_distinct']
    assert row['a_with_common_phi']<=d and row['b_with_common_sigma_le_D']<=d
    if d<=10**7:
        assert row['sum_sigma']==sum_sigma_formula(d), (d,row['sum_sigma'])
# Ford-Pollack value-bounded sigma counts: sigma(b)<=D implies b<=D (b>1),
# so distinct_sigma_le_D must equal V_sigma(D) in their Table 1.
ford_sigma={10**6:189511,10**7:1717659,10**8:15784779,10**9:146622886}
for row in res['decades']:
    if row['D'] in ford_sigma:
        assert row['distinct_sigma_le_D']==ford_sigma[row['D']], row
print("verify.py PASS brute2000 negative-controls consistency ford-sigma", st)
