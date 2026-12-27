"""Audit the manuscript's rounding against a run log, not a substitute for ring.py."""
from fractions import Fraction as F
from math import comb
from pathlib import Path
import re
import sys

if not __debug__:
    raise RuntimeError("enable assertions")

proof = Path("proof.md").read_text()
tables = {}
for line in proof.splitlines():
    if re.match(r"^ \d+&\d+&",line):
        L,a,b,c = line.strip().rstrip(chr(92)).split("&")
        tables.setdefault(int(L),[]).append((F(a),F(b),F(c)))

path = Path(sys.argv[1]) if len(sys.argv)>1 else Path("results.txt")
rows = iter(path.read_text().splitlines())
assert set(tables) == set(range(6,21,2))
for L in range(6,21,2):
    (t,s,dim),(m,ub,lb)=tables[L]
    assert 2*dim == comb(L,L//2) and m == L//2+1
    tag,length,n,num,den,_=next(rows).split()
    assert tag=="singlet" and int(length)==L and int(den)>0
    assert 0 < F(int(num),int(den)) < ub < t/100000
    total=0
    for k in range(int(m)):
        tag,length,j,n,err,_=next(rows).split()
        assert tag=="triplet" and int(length)==L and int(j)==k
        total+=int(n)*(1 if k in [0,L//2] else 2)
        assert int(err)>=0 and t/100000<lb<s/100000-F(int(err)+401*101*int(n),2**48)
    assert total==dim
    assert next(rows)==f"PASS {L} {dim} {t}"
    print(L,"strict bounds",ub,lb)
assert not list(rows)
