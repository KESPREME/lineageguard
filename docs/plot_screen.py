import json, glob, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
B = "/workspace/lineageguard/al_redesign/pilot_v51"
d = json.load(open(f"{B}/screen_v51.json"))["pairs"]
sens = {int(f.split("seed")[1][:-5]): json.load(open(f)) for f in glob.glob(f"{B}/screen_sensitivity_seed*.json")}
keys = [k for k, r in d.items() if r["screen"].get("eligible")]
fig, ax = plt.subplots(1, 2, figsize=(13, 5))
for i, k in enumerate(keys):
    s = d[k]["screen"]
    ax[0].scatter(i, s["med_aug_gap"], c="k", zorder=3, label="seed 11 (locked gate)" if i == 0 else None)
    for r in s["rows"]:
        ax[0].scatter(i + 0.15, r["aug_gap"], c="tab:blue", s=10, alpha=.6, label="per clade, seed 11" if i == 0 and r is s["rows"][0] else None)
    v = [sens[sd][k]["med_aug_gap"] for sd in sens if k in sens[sd]]
    if v: ax[0].scatter([i - 0.15] * len(v), v, marker="x", c="tab:orange", label="seeds 23-71 (descriptive)" if i == 0 else None)
    ax[1].scatter(s["med_zs_auroc"], s["med_aug_gap"], c="k"); ax[1].annotate(k, (s["med_zs_auroc"], s["med_aug_gap"]), fontsize=7)
ax[0].axhline(0.10, ls="--", c="r"); ax[0].set_xticks(range(len(keys))); ax[0].set_xticklabels(keys, rotation=60, ha="right", fontsize=8)
ax[0].set_ylabel("augmented gap (nAUPRC)"); ax[0].legend(fontsize=7); ax[0].set_title("v5.1 headroom: augmented gap")
ax[1].axhline(0.10, ls="--", c="r"); ax[1].axvspan(0.58, 0.88, color="g", alpha=.08)
ax[1].set_xlabel("median zero-shot AUROC (seed 11)"); ax[1].set_ylabel("median augmented gap (seed 11)"); ax[1].set_title("gate region: green band and above red line")
plt.tight_layout(); plt.savefig(f"{B}/plots/screen_v51.png", dpi=130); print("saved")
