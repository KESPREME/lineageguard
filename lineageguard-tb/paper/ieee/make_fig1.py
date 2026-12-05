# Fig. 1 from real project files only.
import pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.family":"serif","font.size":7,"axes.linewidth":0.6,"pdf.fonttype":42})
t3=pd.read_csv("/workspace/lineageguard/postg_sources/studyG_outputs/T3_folds.csv").set_index("target")
mask=pd.read_csv("/workspace/tg/scorer/studyh_scorer/outputs/studyH/O0/mask_cryptic.csv")
# L2 allele audit (Part1 report A2): S266R 163, A381P 23, P334A 21 of 366
l2={"S266R":163,"A381P":23,"P334A":21}; l2["other"]=int(t3.loc["L2","rescued_s"])-sum(l2.values())
fig,(a,b)=plt.subplots(1,2,figsize=(3.5,1.85),gridspec_kw={"width_ratios":[1.05,1]})
x=range(3); labs=["L2","L3","L4"]; w=0.38
a.bar([i-w/2 for i in x],[t3.loc[l,"rescued_r"] for l in labs],w,color="#4d4d4d",label="R")
cols={"S266R":"#c0392b","A381P":"#e67e22","P334A":"#f1c40f","other":"#bdbdbd"}
bot=0
for k,v in l2.items():
    a.bar(-0+w/2,v,w,bottom=bot,color=cols[k],label=f"S: {k}"); bot+=v
for i,l in [(1,"L3"),(2,"L4")]:
    a.bar(i+w/2,t3.loc[l,"rescued_s"],w,color="white",edgecolor="#7f7f7f",hatch="////",lw=0.5,label="S: not audited" if i==1 else None)
for i,l in enumerate(labs):
    a.text(i+w/2,t3.loc[l,"rescued_s"]+6,str(int(t3.loc[l,"rescued_s"])),ha="center",fontsize=6)
    a.text(i-w/2,t3.loc[l,"rescued_r"]+6,str(int(t3.loc[l,"rescued_r"])),ha="center",fontsize=6)
a.set_xticks(list(x)); a.set_xticklabels(labs); a.set_xlabel("Held-out lineage")
a.set_ylabel("Isolates rescued"); a.set_ylim(0,420); a.set_title("(a) Study G rescues by fold",fontsize=7)
a.legend(fontsize=5.5,frameon=False,loc="upper right",handlelength=1,borderaxespad=0.1)
a.spines[["top","right"]].set_visible(False)
other=mask[~mask.allele.isin(["S266R","A381P","P334A","N345K"])]
b.scatter(other.carriers,other.origins_m,s=4,color="#9e9e9e",alpha=0.6,lw=0,label="other uncatalogued ethA")
for k,c in [("S266R","#c0392b"),("A381P","#e67e22"),("P334A","#d4ac0d"),("N345K","#2471a3")]:
    r=mask[mask.allele==k].iloc[0]
    b.scatter(r.carriers,r.origins_m,s=14,color=c,edgecolor="k",lw=0.4,zorder=3)
    b.annotate(f"{k} ({r.carriers}, {r.origins_m})",(r.carriers,r.origins_m),xytext=(-3,3),textcoords="offset points",fontsize=5.3,ha="right")
b.axvspan(10,1000,ymin=0,ymax=0.06,color="#2471a3",alpha=0.12,lw=0)
b.set_xscale("log"); b.set_yscale("log"); b.set_xlim(0.8,600); b.set_ylim(0.8,60)
b.set_xlabel("Carriers (Study H cohort)"); b.set_ylabel("Fitch origins")
b.set_title("(b) Carriers vs Fitch origins",fontsize=7)
b.spines[["top","right"]].set_visible(False)
fig.tight_layout(pad=0.3,w_pad=0.6)
fig.savefig("fig1.pdf"); fig.savefig("fig1.png",dpi=200)
print(l2, len(mask))
