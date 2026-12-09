
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ------------------------------------------------------------------
# FIV viral-dynamics + latent-reservoir SIMULATION (illustrative).
# Standard 4-compartment model (target T, productively infected I,
# latently infected reservoir L, free virus V), parameters adapted
# from HIV dynamics literature (Perelson 1997; Siliciano 2003) with
# large uncertainty for cats. NOT fitted to FIV data; a teaching model.
# Motivation: Kim et al., cART (DTG/TDF/FTC) in FIV cats normalised
# blood counts but did NOT drop plasma viremia (PMC10146003).
# ------------------------------------------------------------------

# rates per day, cells per microliter, virions per mL (arbitrary scale)
lam = 10.0      # target cell production
d   = 0.01      # target cell death
beta= 3.0e-5    # infection rate constant
delta=0.7       # productively infected cell death  (t1/2 ~ 1 day)
p   = 800.0     # virion production per infected cell
c   = 23.0      # free virion clearance (t1/2 ~ 0.7 day)
f   = 0.001     # fraction of new infections that go latent
a   = 0.001     # latent -> active reactivation
dL  = 0.0005    # latent cell death (t1/2 ~ 3.8 yr, HIV-like slow decay)

def deriv(y, epsRT, aMult, killMult):
    T,I,L,V = y
    be = beta*(1-epsRT)          # RT/entry inhibitors cut new infection
    ar = a*aMult                 # latency-reversing agent boosts reactivation
    de = delta*killMult          # immune "kill" of reactivated cells
    dT = lam - d*T - be*T*V
    dI = (1-f)*be*T*V + ar*L - de*I
    dL = f*be*T*V - ar*L - dL_*L
    dV = p*I - c*V
    return np.array([dT,dI,dL,dV])

dL_ = dL
def run(days, y0, epsRT=0.0, aMult=1.0, killMult=1.0, h=0.01):
    n=int(days/h); ys=np.zeros((n+1,4)); ts=np.linspace(0,days,n+1); ys[0]=y0
    for i in range(n):
        y=ys[i]
        k1=deriv(y,epsRT,aMult,killMult)
        k2=deriv(y+h/2*k1,epsRT,aMult,killMult)
        k3=deriv(y+h/2*k2,epsRT,aMult,killMult)
        k4=deriv(y+h*k3,epsRT,aMult,killMult)
        ys[i+1]=np.maximum(y+h/6*(k1+2*k2+2*k3+k4),0.0)
    return ts,ys

# establish infection to setpoint over 150 days
y0=[lam/d, 0.0, 0.0, 1.0]
_,ys0=run(150,y0)
setp=ys0[-1]
print("setpoint  T=%.1f I=%.3f L=%.4f V=%.1f"%tuple(setp))

TRT=1095  # 3 years of treatment
ts, no_tx = run(TRT, setp, epsRT=0.0)
_,  cart  = run(TRT, setp, epsRT=0.95)              # cART: 95% block of new infection
_,  shock = run(TRT, setp, epsRT=0.95, aMult=25, killMult=2.0)  # cART + latency reversal

yrs = ts/365.0
fig,(ax1,ax2)=plt.subplots(1,2,figsize=(12,5))

ax1.semilogy(yrs,np.maximum(no_tx[:,3],1e-2),label="No treatment",color="#888",lw=2)
ax1.semilogy(yrs,np.maximum(cart[:,3],1e-2),label="cART (DTG/TDF/FTC-like)",color="#1f77b4",lw=2)
ax1.semilogy(yrs,np.maximum(shock[:,3],1e-2),label="cART + latency reversal",color="#d62728",lw=2)
ax1.set_xlabel("Years of treatment"); ax1.set_ylabel("Plasma virus (log, arb. units)")
ax1.set_title("Plasma viral load"); ax1.legend(fontsize=9); ax1.grid(alpha=.3)

ax2.plot(yrs,no_tx[:,2],label="No treatment",color="#888",lw=2)
ax2.plot(yrs,cart[:,2],label="cART only",color="#1f77b4",lw=2)
ax2.plot(yrs,shock[:,2],label="cART + latency reversal",color="#d62728",lw=2)
ax2.set_xlabel("Years of treatment"); ax2.set_ylabel("Latent reservoir L (cells/uL)")
ax2.set_title("Latent proviral reservoir"); ax2.legend(fontsize=9); ax2.grid(alpha=.3)

fig.suptitle("FIV reservoir decay under therapy - ILLUSTRATIVE SIMULATION (not fitted to FIV data)",fontsize=12)
fig.tight_layout(rect=[0,0,1,0.96])
out="/workspace/fiv-cure-research/renders/20261209_FIV_reservoir_decay_sim.png"
fig.savefig(out,dpi=130); print("saved",out)

# reservoir half-life summary
def thalf(series):
    L0=series[0,2]; target=L0/2
    idx=np.where(series[:,2]<=target)[0]
    return (ts[idx[0]]/365.0) if len(idx) else None
print("reservoir L0=%.4f"%cart[0,2])
print("cART-only reservoir half-life (yr): %.2f"%thalf(cart))
sh=thalf(shock); print("shock reservoir half-life (yr):", ("%.2f"%sh) if sh else ">3")
print("cART plasma at 1 yr: %.3g ; shock at 1 yr: %.3g"%(cart[int(365/0.01),3],shock[int(365/0.01),3]))
