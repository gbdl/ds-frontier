"""List bosonic field products and literal indexed contractions through weight 8.
No matching, amplitudes or energy estimates here. See Operators.md.
Examples:
    python operators.py wall 4
    python operators.py wall 4 --indices RHH
    python operators.py bulk 8 --indices RRGG --limit 20
    python operators.py plane 4 --indices RR --limit 20
The output intentionally spans. It includes identities and terms eliminated by
further symmetries. It is not a count of independent Wilson coefficients.
"""
import argparse,itertools as it
from pathlib import Path
# tensor blocks (antisymmetric sets), engineering weight
spec={'R':(2,(2,2)),'G':(1,(4,)),'H':(1,(3,)),'F':(2,(2,)),'K':(1,(1,1))}
sectors={'bulk':'RG','wall':'RHF','plane':'RG','collar':'RGKF'}
def words(sec,d):
    names=sectors[sec]
    for counts in it.product(*(range(d//spec[t][0]+1) for t in names)):
        word=''.join(t*n for t,n in zip(names,counts));j=d-sum(spec[t][0] for t in word)
        if j<0 or word.count('F')==1:continue
        if not word and j:continue
        if sec=='bulk':
            nindices=4*len(word)+j;ep=word.count('G')%2
            if nindices<11*ep or (nindices-11*ep)%2:continue
        if sec=='wall' and d%2:continue
        yield j,word
def dist(n,k):
    if k==0:
        if n==0:yield ()
    elif k==1:yield (n,)
    else:
        for a in range(n+1):
            for b in dist(n-a,k-1):yield (a,)+b
def pairings(slots,types,eps,groups):
    # Assign some slots to each volume form, then pair the rest. No
    # contraction within one antisymmetric block by a symmetric metric.
    es=[(kind,size) for kind,size in eps if size>0]
    if es:
        (kind,size),*tail=es
        for chosen in it.combinations([i for i in slots if types[i]==kind],size):
            left=[i for i in slots if i not in chosen]
            for z in pairings(left,types,tail,groups):yield [(kind,chosen)]+z
    elif not slots:yield []
    else:
        a=slots[0]
        for i,b in enumerate(slots[1:],1):
            if types[a]!=types[b] or groups[a]==groups[b]:continue
            # unpaired members of an antisymmetric block are equivalent
            if any(groups[c]==groups[b] and types[c]==types[b] for c in slots[1:i]):continue
            for tail in pairings(slots[1:i]+slots[i+1:],types,(),groups):yield [('pair',(a,b))]+tail
def color(n):
    if n==0:return ['']
    if n==2:return [' delta(12)']
    if n==3:return [' f(123)']
    if n==4:return [' delta(12)delta(34)',' delta(13)delta(24)',' delta(14)delta(23)',' f(12e)f(34e)',' f(13e)f(24e)']
    return []
def operators(sec,d,word):
    j=d-sum(spec[t][0] for t in word)
    if (j,word) not in words(sec,d):raise ValueError('Choose a product in the field order printed by this sector')
    if not word:yield '1';return
    for js in dist(j,len(word)):
        if any(word[i]==word[i+1] and js[i]>js[i+1] for i in range(len(word)-1)):continue
        blocks=[];descs=[];free=[];cur=0
        for k,(t,n) in enumerate(zip(word,js)):
            a=cur
            for m in (1,)*n+spec[t][1]:
                blocks.extend([cur]*m);cur+=m
            descs.append((t,a,a+n,cur))
            if sec in ('plane','collar') and t in 'RG':free.extend(range(a,cur))
        for choice in it.product('tn',repeat=len(free)):
            types=['t']*cur
            for i,x in zip(free,choice):types[i]=x
            nn=types.count('n')
            if sec=='plane':
                if any((types[a:c].count('n')+(t=='G'))%2 for t,a,b,c in descs):continue
                epsets=[(('t',et),('n',en)) for et in (0,6) for en in (0,5)]
            elif sec=='bulk':epsets=[(('t',11*(word.count('G')%2)),)]
            else:epsets=[(),(('t',10),)]
            # Single normal line at the HW wall: every normal slot uses n.
            slots=[i for i in range(cur) if not(sec=='collar' and types[i]=='n')]
            for ep in epsets:
                if any((sum(types[i]==t for i in slots)-sum(v for k,v in ep if k==t))%2 for t in 'tn'):continue
                for join in pairings(slots,types,ep,blocks):
                    ix=['n']*cur;front=[]
                    for kind,indices in join:
                        if kind=='pair':
                            a,b=indices;ix[a]=ix[b]=types[a]+str(a)
                        else:
                            for a in indices:ix[a]=types[a]+str(a)
                            front.append('eps'+kind+'('+','.join(ix[a] for a in indices)+')')
                    factors=['D('+','.join(ix[a:b])+')'+t+'('+','.join(ix[b:c])+')' if b>a else t+'('+','.join(ix[b:c])+')' for t,a,b,c in descs]
                    for col in color(word.count('F')):yield ' '.join(front+factors)+col
def listing(s,d):return [f'D{j}({w})' if j else (w or '1') for j,w in sorted(words(s,d)) ]
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('sector',choices=list(sectors));p.add_argument('d',type=int,choices=range(9));p.add_argument('--indices');p.add_argument('--limit',type=int)
    a=p.parse_args()
    if a.indices:
        for term in it.islice(operators(a.sector,a.d,a.indices),a.limit):print(term)
    else:print('  '.join(listing(a.sector,a.d)))
