import zlib, itertools
from scipy.stats import norm, t
import numpy as np
arms=["B0_source","B1_random","B3_margin","B6_typiclust","LICA_v5","B1s_stratrandom","PPLD"]
off={a:zlib.crc32(a.encode())%1000 for a in arms}; print("offsets",off)
seeds=range(2001,2061); seen={}
coll=[]
for a in arms:
    for s in seeds:
        v=s*97+off[a]
        if v in seen: coll.append((a,s,seen[v]))
        seen[v]=(a,s)
print("collisions eval seeds:",coll)
print("1-0.3^5 =",1-0.3**5, " 0.7^5=",0.7**5)
S=60; tq=t.ppf(0.95,S-1); z80=norm.ppf(0.8); z4=norm.ppf(0.8**0.25)
print("t.95,59",tq,"z80",z80,"z(0.8^.25)",z4)
rho_nb=0.30/0.70
def mde(sdD, nb=False, joint4=False):
    se = sdD*np.sqrt(1/S + (rho_nb if nb else 0))
    zp = z4 if joint4 else z80
    dual = max(0.02, tq*se) + zp*se
    plain = (tq+zp)*se
    return se, plain, dual
print("\nSD_D | SE | MDE plain test | MDE dual gate (1 comp) | MDE dual gate (4 indep comps)")
for sdD in [0.02,0.04,0.0623,0.08,0.10]:
    se,p,d=mde(sdD); _,_,d4=mde(sdD,joint4=True)
    print(f"{sdD:.4f} | {se:.5f} | {p:.4f} | {d:.4f} | {d4:.4f}")
print("\nNB corrected (rho=0.4286):")
for sdD in [0.02,0.04,0.0623,0.08,0.10]:
    se,p,d=mde(sdD,nb=True); _,_,d4=mde(sdD,nb=True,joint4=True)
    print(f"{sdD:.4f} | {se:.5f} | {p:.4f} | {d:.4f} | {d4:.4f}")
# SD_D from SD_cell, k, rho_cell ; with pair-equal weighting effective
print("\nSD_D = SD_cell*sqrt((1+(k-1)rho)/k)")
for sc in [0.055,0.156,0.214]:
  for k in [8,9,12]:
    for r in [0,0.3,0.5]:
      sdD=sc*np.sqrt((1+(k-1)*r)/k); se,p,d=mde(sdD); _,_,d4=mde(sdD,joint4=True); _,pn,dn=mde(sdD,nb=True)
      print(f"SDcell {sc} k {k} rho {r}: SD_D {sdD:.4f} MDE_plain {p:.4f} MDE_dual1 {d:.4f} MDE_dual4 {d4:.4f} | NB: plain {pn:.4f} dual1 {dn:.4f}")
# power at true delta=0.02 under dual gate
print("\nPower at true 0.02 (dual, one comp) =", 1-norm.cdf(0))
# max SD_D for which dual gate (1 comp) MDE<=0.03 etc
for target in [0.03,0.04]:
    sd=(target-0.02)/z80*np.sqrt(S); print("SD_D max for dual-1 MDE",target,":",sd, " NB:", (target-0.02)/z80/np.sqrt(1/S+rho_nb))
