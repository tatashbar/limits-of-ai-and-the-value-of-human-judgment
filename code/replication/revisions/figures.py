"""Generate editable TikZ from exact incentive thresholds and the informed envelope."""
from generate import *
fig=out.parents[2]/'figures'
def fmt(x):return f'{float(x):.7f}'
def emit(name,lines):
    (fig/(name+'.tex')).write_text('\n'.join(lines)+'\n')
lines=[r'\begin{tikzpicture}[x=10.9cm,y=.72cm,font=\sffamily\footnotesize]']
labels=[('R',0),('R',1),('F',1),('F',0)]
for i,(j,b) in enumerate(labels):
    y=4-i
    cut=safe.z/(safe.beta*transition(safe,j,b)[0])
    lines.append(rf'\node[anchor=east,text=ink] at (-.01,{y}) {{$ {j} $, cause {b}}};')
    lines.append(rf'\fill[muted!13] (0,{y-.34}) rectangle (1,{y+.34});')
    if cut<=1:
        u=fmt(cut)
        lines.extend([rf'\fill[teal!16] ({u},{y-.34}) rectangle (1,{y+.34});',
                      rf'\draw[teal,thick] ({u},{y-.34}) -- ({u},{y+.34});',
                      rf'\node[anchor=west,text=teal] at ({u},{y}) {{$ {cut} $}};'])
    else:
        lines.append(rf'\node[anchor=west,text=muted] at (.24,{y}) {{No petition at any feasible gain}};')
for x,t in [(0,'0'),(.2,'.20'),(.5,'.50'),(.75,'.75'),(1,'1')]:
    lines.append(rf'\node[text=ink] at ({x},.28) {{{t}}};')
for x in (.2,.75):
    lines.append(rf'\draw[rust,densely dashed] ({x},.65)--({x},4.4);')
lines += [r'\node[text=muted] at (.5,-.29) {Gain $g$ per qualifying petition};',r'\end{tikzpicture}']
emit('renewal',lines)
raw=json.loads((out/'audit.json').read_text())
h=[(F(a),F(b),tuple(map(F,v)),None) for a,b,v,t in raw['pieces']]
t=F('.41923')
knots=sorted({e[0] for e in h}|{t,I})
y=value(h,t)
def points(a):
    return ' '.join('('+fmt(x)+','+fmt(z)+')' for x,z in a)
lines=[r'\begin{tikzpicture}[font=\sffamily\scriptsize,x=5.18cm,y=8.3cm]']
for i in (0,1):
    lines.append(r'\begin{scope}[xshift='+str(i*6.62)+'cm]')
    label=['Informed welfare','Regret after a threshold report'][i]
    lines.append(r'\node[anchor=west,text=ink,font=\sffamily\bfseries\footnotesize] at (0,.418) {'+label+'};')
    for a in [0,.1,.2,.3]:
        lines.append(rf'\draw[linecol] (0,{a})--(1,{a});')
        lines.append(rf'\node[anchor=east,text=muted] at (0,{a}) {{{a+0.65:.2f}}};' if not i else rf'\node[anchor=east,text=muted] at (0,{a}) {{{a:.1f}}};')
    for x,z in [(0,'0'),(t,'.41923'),(1,'1')]:
        lines.append(rf'\node[text=muted] at ({fmt(x)},-.027) {{{z}}};')
    lines.append(r'\draw[muted,thin] (0,.37)--(0,0)--(1,0);')
    lines.append(rf'\draw[muted,dashed] ({fmt(t)},0)--({fmt(t)},.36);')
    if not i:
        lines.append(r'\draw[rust,thick] plot coordinates {'+points([(0,.35),(t,y-F('.65')),(1,.35)])+'};')
        lines.append(r'\draw[teal,very thick] plot coordinates {'+points([(x,value(h,x)-F('.65')) for x in knots])+'};')
        lines.append(r'\node[text=muted] at (.5,-.064) {Cause frequency $t$};')
    else:
        grid=sorted(set(F(k,100) for k in range(101))|set(knots))
        for left,color in [(True,'teal'),(False,'rust')]:
            curve=[(x,(gap(h,Z,x) if left else gap(h,x,I))[0]) for x in grid]
            lines.append(r'\draw['+color+r',very thick] plot coordinates {'+points(curve)+'};')
        lines.append(rf'\fill[ink] ({fmt(t)},{fmt(gap(h,Z,t)[0])}) circle (1.7pt);')
        lines.append(r'\node[text=muted] at (.5,-.064) {Threshold $\tau$};')
    lines.append(r'\end{scope}')
lines.append(r'\end{tikzpicture}')
emit('report',lines)
print('PASS generated petition and audit diagrams')

