"""Append the complete numerical lookup to the standalone reader."""
from render_values import *
p=here.parent/'paper-section'
intro={
'bulkplane':r'''\textbf{Smooth bulk and frozen OM5.} In the bulk use the homogeneous fields. For the plane use the regular incident fields and split all indices into tangent and normal ones. The fixed-plane reflection keeps an even number of normal indices on a differentiated curvature and an odd number on a differentiated four-form, counting the derivative indices. Normal derivatives cannot be dropped by integration by parts. Plane $d=2$ rows are tests of ingredients with tension and charge fixed.''',
'wall':r'''\textbf{Intrinsic HW wall.} $R$ is intrinsic, $H=\iota_nG$, $F$ is the wall gauge strength and all derivatives are tangential. For the quadratic terms use the paired answer and the matched phase in the main text. The $d=2$ terms enter the normal constraint and the definition of measured length. The gauge kinetic term is fixed. An odd number of $F$'s vanishes on this Cartan field.''',
'collar':r'''\textbf{HW wall with normal data left explicit.} Use projections of the smooth ambient $R,G$ and their derivatives. Derivatives on $F$ and the second fundamental form $K$ are tangential. Every row with $K$ tests only the Yang--Mills part $K_{ab}=(\pi\lp^3/2)(2T_{ab}-I\gamma_{ab}/3)$, with other factors on the incident geometry. This is an alternative to the intrinsic list. The full one-sided junction conditions impose relations and add terms.'''}
def lookup():
    rows=read('catalogue-2200-9.csv');g=defaultdict(list)
    for r in rows:g[r['sector'],int(r['d']),int(r['derivatives']),r['product']].append(r)
    out=['% BEGIN GENERATED LOOKUP']
    for kind,secs in [('bulkplane',('bulk','plane')),('wall',('wall',)),('collar',('collar',))]:
        items=[]
        for sec in secs:
            for s,d,j,w in sorted(g):
                if sec!=s:continue
                a,b=[max(float(r[k]) for r in g[s,d,j,w]) for k in ('norm_bound','raw_bound')]
                items.append((d,prod(w,j),sci(a,True),sci(b,True),s))
        npages=math.ceil(len(items)/82);per=math.ceil(len(items)/npages)
        for page,start in enumerate(range(0,len(items),per)):
            out+=['\\clearpage',r'\noindent\textbf{Direct fractional change per unit coefficient. Numerical upper estimates.}\par\smallskip',r'\begingroup\small',intro[kind],r'\par\smallskip $D^j$ distributes $j$ derivatives in all ways and orders over the product. Each number bounds the magnitude for any one contraction on the stated fields, taking the largest estimate over distributions. The first column of estimates uses unit multilinear norm. The second allows an ordinary literal index contraction, including trace and form factors. Signed examples and symmetry relations take precedence. A zero here refers only to this direct test. Some products are redundant or have no nonzero contraction.\par\medskip',r'\endgroup','\\noindent']
            chunk=items[start:start+per];cut=(len(chunk)+1)//2
            for col in (chunk[:cut],chunk[cut:]):
                out+=[r'\begin{minipage}[t]{.488\linewidth}\scriptsize\setlength{\tabcolsep}{2.5pt}\begin{tabular}{@{}rlrr@{}}\toprule',r'$d$ & Product & Norm & Literal\\\midrule']
                prev=None
                for d,w,a,b,s in col:
                    if kind=='bulkplane' and s!=prev:out+=[r'\multicolumn{4}{@{}l}{\textit{'+('Smooth bulk' if s=='bulk' else 'Frozen OM5')+r'}}\\'];prev=s
                    out+=['%d & $%s$ & $%s$ & $%s$'%(d,w,a,b)+r'\\']
                out+=[r'\bottomrule\end{tabular}\end{minipage}\hfill%']
    return '\n'.join(out)+'\n'
if __name__=='__main__':
    f=p/'main.tex'
    pre=f.read_text().split(r'\begin{document}')[0]
    f.write_text(pre+'\\begin{document}\n'+(p/'barrier-sensitivity.tex').read_text()+lookup()+'\\end{document}\n')
