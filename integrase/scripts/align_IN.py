"""Align FIV (Petaluma, UniProt P16088 chain 844-1124) integrase to HIV-1 HXB2 integrase
(UniProt P04585 chain 1148-1435). Map dolutegravir/INSTI contact residues."""
from Bio import SeqIO, Align
from Bio.Align import substitution_matrices
import json

D='/workspace/molmodel/integrase/data/'
fiv_pol=str(next(SeqIO.parse(D+'FIV_Pet_pol_P16088.fasta','fasta')).seq)
hiv_pol=str(next(SeqIO.parse(D+'HIV1_HXB2_pol_P04585.fasta','fasta')).seq)
FIV_IN=fiv_pol[843:1124]            # 1-based 844..1124
HIV_IN=hiv_pol[1147:1435]           # 1-based 1148..1435
open(D+'FIV_IN_Petaluma.fasta','w').write('>FIV_IN_Petaluma_P16088_844-1124\n'+FIV_IN+'\n')
open(D+'HIV1_IN_HXB2.fasta','w').write('>HIV1_IN_HXB2_P04585_1148-1435\n'+HIV_IN+'\n')

al=Align.PairwiseAligner()
al.substitution_matrix=substitution_matrices.load('BLOSUM62')
al.open_gap_score=-11; al.extend_gap_score=-1; al.mode='global'
aln=al.align(HIV_IN,FIV_IN)[0]
a,b=aln[0],aln[1]
ident=sum(1 for x,y in zip(a,b) if x==y and x!='-')
alncols=sum(1 for x,y in zip(a,b) if x!='-' and y!='-')
sm=al.substitution_matrix
sim=sum(1 for x,y in zip(a,b) if x!='-' and y!='-' and sm[x,y]>0)
print(f"HIV-1 IN {len(HIV_IN)} aa vs FIV IN {len(FIV_IN)} aa")
print(f"aligned columns (no gap): {alncols}  identities: {ident} ({100*ident/alncols:.1f}%)  similar(BLOSUM62>0): {sim} ({100*sim/alncols:.1f}%)")

# build HIV->FIV position map
hpos=fpos=0; m={}
for x,y in zip(a,b):
    if x!='-': hpos+=1
    if y!='-': fpos+=1
    if x!='-': m[hpos]=(x, y, fpos if y!='-' else None)

# Key positions. DDE triad + DTG/INSTI contacts + resistance positions.
KEY={
 64:'catalytic D (DDE triad, Mg2+ A)',
 65:'C65 active-site wall',
 66:'T66 - INSTI resistance (T66I/A/K)',
 67:'H67',
 92:'E92 - INSTI resistance (E92Q)',
 93:'T93',
116:'catalytic D (DDE triad, Mg2+ B)',
117:'N117 - resistance',
118:'G118 - resistance (G118R)',
119:'S119',
120:'N120',
121:'F121 - resistance, halobenzyl stacking',
138:'E138 - DTG resistance (E138K)',
140:'G140 - DTG resistance (G140S)',
143:'Y143 - RAL resistance, stacks RAL oxadiazole',
145:'P145',
146:'Q146',
147:'S147',
148:'Q148 - major DTG/RAL resistance (Q148H/K/R)',
149:'G149',
151:'V151',
152:'catalytic E (DDE triad)',
153:'N153',
155:'N155 - RAL resistance (N155H)',
159:'K159 - DTG contact',
230:'R231/Y-region (CTD)',
}
rows=[]
print("\nHIV-1 pos  HIV aa -> FIV aa (FIV IN numbering)   status   note")
for p in sorted(KEY):
    if p not in m: continue
    hx,fy,fp=m[p]
    st='IDENTICAL' if hx==fy else ('similar' if fy!='-' and sm[hx,fy]>0 else 'DIFFERENT')
    rows.append(dict(hiv_pos=p,hiv_aa=hx,fiv_aa=fy,fiv_pos=fp,status=st,note=KEY[p]))
    print(f"  {p:>4}      {hx}  ->  {fy}   (FIV {fp})   {st:10s} {KEY[p]}")

json.dump(dict(hiv_in_len=len(HIV_IN),fiv_in_len=len(FIV_IN),aligned_cols=alncols,
               identities=ident,pct_identity=round(100*ident/alncols,1),
               similar=sim,pct_similar=round(100*sim/alncols,1),key_positions=rows),
          open('/workspace/molmodel/integrase/results/IN_alignment_summary.json','w'),indent=2)
with open('/workspace/molmodel/integrase/results/IN_alignment.txt','w') as fh:
    fh.write(str(aln))
