from Bio import SeqIO, Align
from Bio.Align import substitution_matrices
fiv=str(next(SeqIO.parse('data/P16088.fasta','fasta')).seq)
hiv=str(next(SeqIO.parse('data/P04585_HIV1_HXB2_pol.fasta','fasta')).seq)
# FIV RT chain = 155-690 (UniProt P16088 feature). RT-local numbering = polyprotein - 154
fiv_rt=fiv[154:690]
# HIV-1 RT p66 starts at PISPIETVPVK (HXB2 gag-pol 588) and is 560 aa
i=hiv.find('PISPIETVPVK'); hiv_rt=hiv[i:i+560]
assert hiv_rt[182:186]=='YMDD', hiv_rt[180:190]
al=Align.PairwiseAligner(); al.substitution_matrix=substitution_matrices.load('BLOSUM62')
al.open_gap_score=-11; al.extend_gap_score=-1; al.mode='global'
a=al.align(hiv_rt,fiv_rt)[0]
ha,fa=a[0],a[1]
ident=sum(1 for x,y in zip(ha,fa) if x==y and x!='-')
aln_cols=sum(1 for x,y in zip(ha,fa) if x!='-' and y!='-')
print(f'global identity {ident}/{aln_cols} aligned cols = {100*ident/aln_cols:.1f}% ; score {a.score:.0f}')
# map HIV residue number -> FIV residue number
hmap={}; hi=0; fi=0
for x,y in zip(ha,fa):
    if x!='-': hi+=1
    if y!='-': fi+=1
    if x!='-': hmap[hi]=(x, fi if y!='-' else None, y)
key={65:'dNTP phosphate binding (K65R = TFV resistance)',70:'K70 (TAM/AZT resistance)',72:'R72 dNTP binding',110:'D110 catalytic',113:'D113 (near 3\'-OH/TFV)',115:'Y115 dNTP sugar gate',151:'Q151 dNTP sugar/base',183:'Y183 YMDD',184:'M184 YMDD (3TC resistance)',185:'D185 catalytic',186:'D186 catalytic',215:'T215 (AZT TAM)',219:'K219 (AZT TAM)',41:'M41 (AZT TAM)'}
rows=[]
for h in sorted(key):
    hx,f,fy=hmap[h]
    rows.append((h,hx,f,fy,hx==fy,key[h]))
    print(f'HIV {hx}{h:<4} -> FIV {fy}{f}   {"IDENTICAL" if hx==fy else "differs "}  {key[h]}')
import json; json.dump([{'hiv_num':r[0],'hiv_aa':r[1],'fiv_num':r[2],'fiv_aa':r[3],'identical':r[4],'role':r[5]} for r in rows],open('out/active_site_map.json','w'),indent=1)
with open('out/rt_alignment.txt','w') as fh:
    fh.write(str(a))
