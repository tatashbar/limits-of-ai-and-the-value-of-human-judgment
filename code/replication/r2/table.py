"""Typeset the informed maxima for the four possible patterns of differences."""
from pathlib import Path
from fractions import Fraction
import json
root=Path(__file__).resolve().parents[2]
v=json.loads((root/'replication/r2/results/certificates.json').read_text())['balanced']
rows=[r'\begin{tabular}{@{}lrrr@{}}',r'\toprule Bits differing besides $T$ & $A$ & $H$ & $AH$\\\midrule']
def pattern(row):
    a,b=row['p']
    return (a[0]!=b[0],a[1]!=b[1])
for i,k,z in [(0,0,'Neither'),(1,0,'Diagnostic only'),(0,1,'Pilot only'),(1,1,'Both')]:
    x=[max(Fraction(row['value']) for row in v[j] if pattern(row)==(i,k)) for j in ('A','H','AH')]
    labels=[str(10**11*y).rjust(11,'0').rstrip('0') for y in x]
    assert all((10**11*y).denominator==1 for y in x)
    rows.append(z+' & .'+ ' & .'.join(labels)+r'\\')
rows.extend([r'\bottomrule',r'\end{tabular}'])
(root/'figures/balanced.tex').write_text('\n'.join(rows)+'\n')

# Figure 6. The exact fee boundaries come from the game, then are scaled to thousandths.
data=json.loads((root/'replication/r2/results/certificates.json').read_text())['profiles']
pic=[r'\begin{tikzpicture}[x=1.47cm,y=.52cm,font=\sffamily\footnotesize]']
for key,y in [('0',3),('1/20',1)]:
    item=data[key]
    for name,h,cut in [('Fixed',y,item['fixed_price']),('Lottery',y-1,item['dual'][-2]['fee'])]:
        val=1000*float(Fraction(cut))
        name=('$\\eta='+('0' if key=='0' else '.05')+'$   '+name) if h==y else name
        pic.append(r'\node[anchor=east,text=ink] at (0,'+str(h)+'){'+name+'};')
        pic.append(r'\draw[line width=4pt,linecol] (0,'+str(h)+') -- (8,'+str(h)+');')
        pic.append(r'\draw[line width=4pt,teal] (0,'+str(h)+') -- ('+str(val)+','+str(h)+');')
        pic.append(r'\draw[teal,fill=white,line width=1pt] ('+str(val)+','+str(h)+') circle (2.2pt);')
        pic.append(r'\node[anchor=west,text=ink] at ('+str(val+.06)+','+str(h)+'){'+format(val,'.3f')+'};')
pic.extend([r'\foreach \x in {0,2,4,6,8} {\node[text=muted] at (\x,-1){\x};}',r'\end{tikzpicture}'])
(root/'figures/fees.tex').write_text('\n'.join(pic)+'\n')
