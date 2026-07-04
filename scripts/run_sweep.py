#!/usr/bin/env python3
import subprocess, re, os, sys, csv
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

NS3   = os.path.expanduser("~/ns-3-dev")
PROG  = "ris-city"
SEEDS = [42, 7, 13]     
RADII = [50, 100, 150, 200, 250, 300, 400, 500]
FAST  = 1               

def run_sim(radius, seed=42, fast=1):
    # Added --ris_elements=4096 explicitly to support the new parameter
    cmd=[f"{NS3}/ns3","run",f"scratch/{PROG}","--", f"--radius={radius}",f"--fast={fast}",f"--seed={seed}", "--ris_elements=4096"]
    print(f"  r={radius:4d}m seed={seed} ...",end=" ",flush=True)
    try:
        res=subprocess.run(cmd,cwd=NS3,capture_output=True,text=True,timeout=150 if fast else 700)
        out=res.stdout+res.stderr
    except subprocess.TimeoutExpired:
        print("TIMEOUT"); return None
    except Exception as e:
        print(f"ERR:{e}"); return None
    m=re.search(r"RESULT_CSV\s+([\d.,eE+\-]+)",out)
    if not m:
        print("PARSE FAIL"); return None
    v=[float(x) for x in m.group(1).split(",")]
    d={"r":v[0],"tp":v[1],"si":v[2],"cov":v[3],"out":v[4],"edge":v[5],"tcp":v[6],"ref4g":v[7],"ref5g":v[8],"refpub":v[9]}
    print(f"Tput={d['tp']:.1f}Mbps SINR={d['si']:.1f}dB Cov={d['cov']:.0f}%")
    return d

print("=================================================================")
print("  6G Hybrid RIS vs 4G/5G/Published RIS — REAL ns-3 sweep")
print("  Spatial Filtering Engaged | Dynamic Mobility Bounds Fixed")
print("=================================================================")

all_results = {}
for r in RADII:
    all_results[r] = []
    for seed in SEEDS:
        d = run_sim(r, seed=seed, fast=FAST)
        if d: all_results[r].append(d)

def agg(results, key):
    vals=[d[key] for d in results if d]
    if not vals: return 0,0
    return np.mean(vals), np.std(vals)

radii=[r for r in RADII if all_results[r]]

tp_m,tp_e = zip(*[agg(all_results[r],"tp") for r in radii])
si_m,si_e = zip(*[agg(all_results[r],"si") for r in radii])
cv_m,cv_e = zip(*[agg(all_results[r],"cov") for r in radii])
ed_m,ed_e = zip(*[agg(all_results[r],"edge") for r in radii])
tc_m,tc_e = zip(*[agg(all_results[r],"tcp") for r in radii])

r4g_tp=all_results[radii[0]][0]["ref4g"] if all_results[radii[0]] else 75
r5g_tp=all_results[radii[0]][0]["ref5g"] if all_results[radii[0]] else 280
rpb_tp=all_results[radii[0]][0]["refpub"] if all_results[radii[0]] else 250

peak_tp=max(tp_m); peak_r=radii[list(tp_m).index(peak_tp)]

with open("sweep_comparison.csv","w",newline="") as f:
    w=csv.writer(f)
    w.writerow(["radius","tp_mean","tp_std","sinr_mean","sinr_std","cov_mean","cov_std","edge_mean","edge_std","tcp_mean","tcp_std","ref_4G_Mbps","ref_5G_Mbps","ref_pubRIS_Mbps"])
    for i,r in enumerate(radii):
        w.writerow([r,f"{tp_m[i]:.2f}",f"{tp_e[i]:.2f}",f"{si_m[i]:.2f}",f"{si_e[i]:.2f}",f"{cv_m[i]:.2f}",f"{cv_e[i]:.2f}",f"{ed_m[i]:.2f}",f"{ed_e[i]:.2f}",f"{tc_m[i]:.2f}",f"{tc_e[i]:.2f}",f"{r4g_tp:.1f}",f"{r5g_tp:.1f}",f"{rpb_tp:.1f}"])
print("\n[CSV] sweep_comparison.csv saved")

fig=plt.figure(figsize=(16,11))
gs=gridspec.GridSpec(2,3,fig,hspace=0.4,wspace=0.35)
axes=[fig.add_subplot(gs[i//3,i%3]) for i in range(6)]
fig.suptitle("6G Hybrid RIS City Coverage (Strict Spatial Filtering)", fontsize=14,fontweight='bold')

C6G='#2ca02c'; C5G='#1f77b4'; C4G='#ff7f0e'; CPUB='#9467bd'; CLW=2.5

# (c) Coverage probability
ax=axes[2]
ax.errorbar(radii,cv_m,yerr=cv_e,color=C6G,marker='D',lw=CLW,capsize=4,label='6G Hybrid RIS')
ax.axhline(75,color=C4G,ls='-.',lw=1.5,alpha=0.8,label='4G typical (75%)')
ax.axhline(85,color=C5G,ls='-.',lw=1.5,alpha=0.8,label='5G typical (85%)')
ax.axhline(88,color=CPUB,ls='-.',lw=1.5,alpha=0.8,label='Pub.RIS (88%)')
ax.axhline(95,color='red',ls='--',lw=1.5,label='95% QoS target')
ax.set_xlabel('Cell Radius (m)',fontweight='bold')
ax.set_ylabel('Coverage Probability (%)',fontweight='bold')
ax.set_title('(c) Coverage vs Radius',fontweight='bold')
ax.set_ylim(0,105);ax.legend(fontsize=7);ax.grid(True,alpha=0.3)

# (a) Average throughput
ax=axes[0]
ax.errorbar(radii,tp_m,yerr=tp_e,color=C6G,marker='o',lw=CLW,capsize=4,label='6G Hybrid RIS (ours)')
ax.annotate(f'Optimal r={peak_r}m\n{peak_tp:.0f} Mbps', 
            xy=(peak_r, peak_tp), xytext=(peak_r+20, peak_tp-300),
            arrowprops=dict(facecolor='black', shrink=0.05, width=1.5, headwidth=6),
            fontsize=9, fontweight='bold')
ax.set_xlabel('Cell Radius (m)',fontweight='bold')
ax.set_ylabel('Avg Throughput (Mbps)',fontweight='bold')
ax.set_title('(a) Throughput vs Radius',fontweight='bold')
ax.legend(fontsize=7);ax.grid(True,alpha=0.3);ax.set_ylim(bottom=0)

# (b) Average SINR
ax=axes[1]
ax.errorbar(radii,si_m,yerr=si_e,color=C6G,marker='^',lw=CLW,capsize=4,label='6G Hybrid RIS')
ax.axhline(-2,color=C4G,ls='-.',lw=1.5,alpha=0.8,label='4G typ. edge (−2dB)')
ax.axhline(8,color=C5G,ls='-.',lw=1.5,alpha=0.8,label='5G typ. edge (8dB)')
ax.set_xlabel('Cell Radius (m)',fontweight='bold')
ax.set_ylabel('Avg SINR (dB)',fontweight='bold')
ax.set_title('(b) SINR vs Radius',fontweight='bold')
ax.legend(fontsize=7);ax.grid(True,alpha=0.3)

# (d) Cell-edge throughput
ax=axes[3]
ax.errorbar(radii,ed_m,yerr=ed_e,color=C6G,marker='s',lw=CLW,capsize=4,label='6G Hybrid RIS edge')
ax.set_xlabel('Cell Radius (m)',fontweight='bold')
ax.set_ylabel('Cell-Edge Throughput (Mbps)',fontweight='bold')
ax.set_title('(d) Edge Throughput vs Radius',fontweight='bold')
ax.legend(fontsize=7);ax.grid(True,alpha=0.3);ax.set_ylim(bottom=0)

# (e) TCP goodput
ax=axes[4]
ax.errorbar(radii,tc_m,yerr=tc_e,color=C6G,marker='*',lw=CLW,capsize=4,ms=10,label='6G L7 TCP')
ax.set_xlabel('Cell Radius (m)',fontweight='bold')
ax.set_ylabel('TCP Goodput/UE (Mbps)',fontweight='bold')
ax.set_title('(e) L7 TCP vs Radius',fontweight='bold')
ax.legend(fontsize=7);ax.grid(True,alpha=0.3);ax.set_ylim(bottom=0)

# (f) Summary bar chart at r=150m
ax=axes[5]
r_compare=150
idx_c=radii.index(r_compare) if r_compare in radii else 0
bars_tp=[r4g_tp,r5g_tp,rpb_tp,tp_m[idx_c]]
bars_lbl=['4G LTE','5G NR FR1','Passive RIS','6G Hybrid RIS']
colors=[C4G,C5G,CPUB,C6G]
bars=ax.bar(bars_lbl,bars_tp,color=colors,alpha=0.85,edgecolor='white',lw=1.5)
if len(tp_e)>idx_c:
    ax.errorbar([3],[tp_m[idx_c]],yerr=[tp_e[idx_c]],fmt='none',color='black',capsize=5,lw=2)
for bar,val in zip(bars,bars_tp):
    ax.text(bar.get_x()+bar.get_width()/2,bar.get_height()+5,f'{val:.0f}',ha='center',va='bottom',fontsize=9,fontweight='bold')
ax.set_ylabel('Average Throughput (Mbps)',fontweight='bold')
ax.set_title(f'(f) System Comparison at r={r_compare}m',fontweight='bold')
ax.grid(True,alpha=0.3,axis='y');ax.set_ylim(0,max(bars_tp)*1.25)

plt.savefig('comparison_all_systems.png',dpi=300,bbox_inches='tight')
print("[Plot] comparison_all_systems.png saved")

print("\n=================================================================")
print("  OPTIMALITY METRICS EXTRACTED")
print("=================================================================")
print(f"Optimal Cell Radius (Max Tput) : {peak_r} m")
print(f"Peak Average Throughput        : {peak_tp:.1f} Mbps")
print(f"Max Coverage Probability       : {max(cv_m):.1f} % (at r={radii[list(cv_m).index(max(cv_m))]}m)")
