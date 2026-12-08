"""Build a CRUDE FIV integrase active-site model by threading FIV IN (UniProt P16088, 844-1124)
residues onto the HIV-1 intasome chain A pocket of PDB 6PUW (HIV-1 CSC + 2 Mg + bictegravir).
Only pocket-lining residues (<=12 A of the crystal INSTI) are substituted; backbone is unchanged.
THIS IS NOT AN EXPERIMENTAL STRUCTURE."""
import numpy as np, json
from Bio import SeqIO, Align
from Bio.Align import substitution_matrices
D='/workspace/molmodel/integrase/data/'
three={'A':'ALA','R':'ARG','N':'ASN','D':'ASP','C':'CYS','Q':'GLN','E':'GLU','G':'GLY','H':'HIS',
       'I':'ILE','L':'LEU','K':'LYS','M':'MET','F':'PHE','P':'PRO','S':'SER','T':'THR','W':'TRP',
       'Y':'TYR','V':'VAL'}

fiv=str(next(SeqIO.parse(D+'FIV_Pet_pol_P16088.fasta','fasta')).seq)[843:1124]
hiv=str(next(SeqIO.parse(D+'HIV1_HXB2_pol_P04585.fasta','fasta')).seq)[1147:1435]
al=Align.PairwiseAligner(); al.substitution_matrix=substitution_matrices.load('BLOSUM62')
al.open_gap_score=-11; al.extend_gap_score=-1; al.mode='global'
a,b=al.align(hiv,fiv)[0][0],al.align(hiv,fiv)[0][1]
hp=fp=0; m={}
for x,y in zip(a,b):
    if x!='-': hp+=1
    if y!='-': fp+=1
    if x!='-': m[hp]=(x,y,fp if y!='-' else None)

# pocket shell from 6PUW
lig=[];res={}
for l in open(D+'6PUW.pdb'):
    if not l.startswith(('ATOM','HETATM')): continue
    xyz=np.array([float(l[30+8*i:38+8*i]) for i in range(3)])
    if l[17:20].strip()=='KLQ': lig.append(xyz)
    elif l.startswith('ATOM'): res.setdefault((l[21],int(l[22:26]),l[17:20].strip()),[]).append(xyz)
lig=np.array(lig)
muts=[];kept=[];skipped=[]
for (ch,num,rn),xyzs in sorted(res.items()):
    d=min(np.linalg.norm(x-l) for x in xyzs for l in lig)
    if d>12.0 or ch!='A': continue
    hx,fy,fpn = m.get(num,(None,None,None))
    if hx is None or three.get(hx)!=rn:
        skipped.append((ch,num,rn,'no/odd alignment map')); continue
    if fy in (None,'-'):
        skipped.append((ch,num,rn,'gap in FIV')); continue
    if fy==hx: kept.append((num,rn)); continue
    muts.append(dict(chain=ch,resi=num,hiv=rn,fiv=three[fy],fiv_pos=fpn,min_dist_to_lig=round(d,2)))

print(f'Pocket shell (chain A, <=12 A of bictegravir): {len(muts)+len(kept)+len(skipped)} residues')
print(f'  identical HIV/FIV (unchanged): {len(kept)}')
print(f'  substituted to FIV           : {len(muts)}')
print(f'  skipped (gap/unmappable)     : {len(skipped)}')
for s in skipped: print('    skip',s)
print('\n Mutations applied (HIV-1 numbering -> FIV residue):')
for x in muts: print(f"   A/{x['resi']:>3} {x['hiv']}->{x['fiv']}  (FIV IN pos {x['fiv_pos']}, {x['min_dist_to_lig']} A from ligand)")
json.dump(dict(mutations=muts,unchanged=kept,skipped=skipped),
          open('/workspace/molmodel/integrase/results/fiv_threading_mutations.json','w'),indent=2)

with open('/workspace/molmodel/integrase/scripts/thread_fiv.pml','w') as fh:
    fh.write(f"load {D}6PUW.pdb, hiv\nremove solvent\nremove resn KLQ\n")
    fh.write('wizard mutagenesis\n')
    for x in muts:
        fh.write(f"refresh_wizard\ncmd.get_wizard().set_mode('{x['fiv']}')\n"
                 f"cmd.get_wizard().do_select('/hiv//{x['chain']}/{x['resi']}')\ncmd.get_wizard().apply()\n")
    fh.write("set_wizard\nsave /workspace/molmodel/integrase/data/FIV_IN_model_threaded.pdb, hiv\n")
    fh.write("print('threaded residues written')\nquit\n")
print('\nwrote scripts/thread_fiv.pml')
