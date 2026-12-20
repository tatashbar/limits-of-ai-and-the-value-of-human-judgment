"""Write the continuous piecewise-affine curves from the rational certificates."""
import json
from pathlib import Path
from fractions import Fraction as Q
root=Path(__file__).resolve().parents[2]
env=json.loads((root/'replication/discovery/results/regions.json').read_text())
def fmt(x):return format(float(Q(x)),'.9f')
out=[r'\begin{tikzpicture}[x=4.02cm,y=13cm,font=\sffamily\footnotesize]']
for i,(key,title) in enumerate([('new',r'New barrier $\nu$'),('stale',r'Stale key $\gamma$'),('reach',r'Reach factor $\rho$')]):
    nodes=env[key]['nodes']
    out.append(r'\begin{scope}[xshift='+str(i*4.83)+'cm]')
    p='--'.join('('+fmt(k[0])+','+fmt(k[-1])+')' for k in nodes)
    out.append(r'\fill[teal!10] (0,0)--'+p+r'--(1,0)--cycle;')
    for y in ('0','.1','.2'):
        out.append(r'\draw[linecol] (1,'+y+')--(0,'+y+')'+(r'node[left,ink]{'+y+'}' if i==0 else '')+';')
    out.append(r'\draw[ink] (0,.2)--(0,0)--(1,0);')
    out.append(r'\foreach \x in {0,.5,1} \draw[ink] (\x,0)--++(0,-.004) node[below]{\x};')
    out.append(r'\node[ink] at (.5,.224) {\bfseries '+title+'};')
    out.append(r'\draw[teal,very thick,line join=round] '+p+';')
    x,y=max(((Q(k[0]),Q(k[-1])) for k in nodes),key=lambda t:t[1])
    out.append(r'\fill[teal] ('+fmt(x)+','+fmt(y)+') circle (2pt);')
    x=next(Q(k[0]) for k in (reversed(nodes) if key=='reach' else nodes) if Q(k[-1])==0)
    out.append(r'\draw[rust,fill=white,line width=1pt] ('+fmt(x)+',0) circle (2pt);')
    out.append(r'\draw[densely dotted,rust] ('+fmt(x)+',.009)--('+fmt(x)+',.074);')
    out.append(r'\node[rust,fill=white,inner sep=1pt] at ('+fmt(x)+',.084) {%.4f};'%float(x))
    out.append(r'\end{scope}')
out.append(r'\end{tikzpicture}')
(root/'figures/discovery.tex').write_text('\n'.join(out)+'\n')

