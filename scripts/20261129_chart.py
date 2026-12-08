import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
data=[("Indinavir",-11.40),("Saquinavir",-11.16),("TL-3 (ref)",-10.67),("Tipranavir",-10.45),("Lopinavir",-10.28),("Atazanavir",-10.10),("Ritonavir",-10.06),("Nelfinavir",-10.03),("Darunavir",-8.85)]
names=[d[0] for d in data]; vals=[d[1] for d in data]
colors=["#2e7d32" if n.startswith("Indinavir") else ("#9e9e9e" if "ref" in n else "#5b8def") for n in names]
fig,ax=plt.subplots(figsize=(9,5))
bars=ax.barh(names[::-1],vals[::-1],color=colors[::-1])
ax.set_xlabel("AutoDock Vina score (kcal/mol) — lower = tighter predicted binding")
ax.set_title("My Nov 11 FIV protease (1B11) dock — indinavir also an MD lead in Dave et al. 2026",fontsize=10.5)
for b,v in zip(bars,vals[::-1]): ax.text(v-0.05,b.get_y()+b.get_height()/2,f"{v:.2f}",va="center",ha="right",color="white",fontsize=9)
ax.axvline(-10.67,ls="--",color="#555",lw=1)
txt="Indinavir = my #1 here AND a stable lead in\nDave et al. 2026 (docking+MD, independent lab/method)"
ax.annotate(txt,xy=(-11.40,8),xytext=(-9.7,6.2),fontsize=8.5,color="#2e7d32",arrowprops=dict(arrowstyle="->",color="#2e7d32"))
fig.text(0.01,0.01,"Docking = rough prediction, not proof of activity. FIV protease is less drug-sensitive than HIV protease. Not vet advice.",fontsize=7,color="#777")
plt.tight_layout(rect=[0,0.03,1,1])
out="/workspace/molmodel/renders/20261129_indinavir_convergence.png"
plt.savefig(out,dpi=150); print(out)