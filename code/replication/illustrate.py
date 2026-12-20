"""Build the prior diagram and its tabulated certificate from the independent run."""
from pathlib import Path
from fractions import Fraction as Q
import json
root = Path(__file__).resolve().parent
output = root.parent / "figures"
data = json.loads((root / "linked.json").read_text())["prior_regions"]
nodes = [{k: Q(v) for k,v in row.items()} for row in data["nodes"]]
peak=Q(data["maxima"]["joint"]["p"])
gap=Q(data["maxima"]["joint"]["value"])
table=[r"\begin{tabular}{@{}lrrrrr@{}}",r"\toprule",
       r"$\pi$ & A & H & AH & $\Delta_{\rm review}$ & $\Delta_{\rm best}$\\\midrule"]
for z in nodes:
    row=['$'+str(z["p"])+'$']+[f"{float(z[key]):.7f}" for key in ("A","H","AH","review","joint")]
    if z['p']==peak:
        row[-1]=r'\textbf{'+row[-1]+'}'
    table.append(' & '.join(row)+r'\\')
table.extend([r"\bottomrule",r"\end{tabular}"])
(output/"nodes.tex").write_text("\n".join(table)+"\n")
# Window spans [0.42,0.52]. Units on the two axes are 0.1 and 0.01.
def pt(p,y):
    return f"({float(10*(p-Q('.42'))):.10f},{float(100*y):.10f})"
xy = [pt(Q('.42'),0)]+[pt(z["p"],z["joint"]) for z in nodes if Q('.42')<z['p']<Q('.52')]+[pt(Q('.52'),0)]
p=pt(peak,gap)
e=pt(Q('0.5'),Q(data['equal_prior']['joint']))
tikz=[r"\begin{tikzpicture}[x=12.7cm,y=4.20cm,font=\sffamily\footnotesize]",
      r"\fill[teal!12] "+"--".join(xy)+r"--cycle;",
      r"\foreach \y/\s in {0/0,.2/.002,.4/.004,.6/.006,.8/.008} \draw[linecol] (1,\y)--(0,\y) node[left,ink]{\s};",
      r"\draw[ink] (0,.86)--(0,0)--(1,0);",
      r"\foreach \x/\s in {0/.42,.2/.44,.4/.46,.6/.48,.8/.50,1/.52} \draw[ink] (\x,0)--++(0,-.02)node[below]{\s};",
      r"\node[ink,anchor=west] at (0,.97) {Gain over the better standalone office};",
      r"\node[ink] at (.5,-.19) {Prior probability of the plus economy};",
      r"\draw[teal,very thick] "+"--".join(xy)+";",
      r"\draw[densely dashed,muted] "+p+"--"+pt(peak,0)+";",
      r"\fill[teal] "+p+r" circle[radius=2pt] node[right=6pt] {Peak at .468093};",
      r"\fill[rust] "+e+r" circle[radius=2pt] node[above right] {Equal prior};",
      r"\end{tikzpicture}"]
(output/'priors.tex').write_text('\n'.join(tikz)+'\n')
# Check the option value decomposition against the independently solved pilot policies.
fee = json.loads((root/'m3/results/fee_region.json').read_text())
v=fee['after_diagnostic']
a,b = [Q(v[key]["plain"]) for key in ('l+','l-')]
c,d = [Q(v[key]["public"]) for key in ('l+','l-')]
cost = Q('.05')
X, Y = (a+b)/2, (c+d)/2
switch = min((a-c)/2,(d-b)/2)
M = max(X,Y)-cost
opportunity = Q(data['equal_prior']['A'])-M
assert (X,Y)==(Q('.24845488'),Q('.28144957504'))
assert (switch,opportunity)==(Q('.02195494368'),Q('.02092653696'))
assert switch-opportunity==Q(data['equal_prior']['joint'])==Q('.00102840672')
assert 2*(switch-opportunity)==Q(fee['fee_at_four_fifths'])
assert Q('.38')*Q('.0105')/(Q('.38')*Q('.0105')+Q('.62')*Q('.0075'))==Q(data['B_switch'])
assert Q('.96')*2*Q('.05')**2/(2*Q('.40')*Q('.05'))==Q('.12')
print("PASS  analytic audit value, procedure flexibility, prior display and table")
