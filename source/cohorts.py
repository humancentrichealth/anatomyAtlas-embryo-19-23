# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
from bisect import bisect_right
from collections import defaultdict
from pathlib import Path
import sys
from native_cap_audit import geometry,screen

q=Path(sys.argv[1])/"core.10d"
p,f,*_=geometry(q)
order=['neurocoel','connected-blood','myocardium','pericardium','bowel','right-hand','right-foot','left-hand','left-foot','body','body-inner','metanephros-r','metanephros-l','cartilage']
bounds=[0]
for a in order:
    bounds.append(bounds[-1]+len(geometry(q.parent/(a+'.10d'))[1]))
assert bounds[-1]==len(f)
co=defaultdict(list)
stats=screen(q,True)
def xyz(t):
    return tuple(round(sum(p[a][axis] for a in f[t])*1000/3,2) for axis in range(3))
for i,j in stats['firstPairs']:
    co[(order[bisect_right(bounds,i)-1],order[bisect_right(bounds,j)-1])].append((i,j))
for k,v in co.items():
    print(k,len(v),[(a,b,xyz(a),xyz(b)) for a,b in v[:7]])
print({k:v for k,v in stats.items() if k!='firstPairs'})
