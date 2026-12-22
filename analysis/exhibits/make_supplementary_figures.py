#!/usr/bin/env python3
"""Supplementary plots from the released aggregate calibration and paired tables."""
import csv
import os
import math
from pathlib import Path
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
import numpy as np

HERE=Path(__file__).resolve().parent
INP = Path(os.environ["REPRO_INPUT"])
OUT = Path(os.environ["REPRO_OUTPUT"])
SRC=OUT/"source_data"
SRC.mkdir(parents=True,exist_ok=True)
DARK="#263746"; MID="#687783"; GRID="#E2E7EA"
BLUE="#356C9A"; TEAL="#4E9A9A"; RUST="#BE715E"; GOLD="#B88735"; VIOLET="#8778A9"
COLORS={"ZhangYF_2020":BLUE,"ZhangXY_2021":TEAL,"GuYY_2017":VIOLET}
FAMILIES=["ds2_6M","ds2_12M","ds3_3M","ds4_post","mao_1M"]
FLABEL={"ds2_6M":"Taiwan · 6 mo","ds2_12M":"Taiwan · 12 mo","ds3_3M":"Korea · 3 mo","ds4_post":"Russia · 1–3 d","mao_1M":"China · 1 mo"}
FCOLOR={"ds2_6M":BLUE,"ds2_12M":TEAL,"ds3_3M":VIOLET,"ds4_post":RUST,"mao_1M":GOLD}
mpl.rcParams.update({"font.family":"sans-serif","font.sans-serif":["Arial","DejaVu Sans","Liberation Sans"],"font.size":6.5,"axes.labelsize":6.5,"axes.titlesize":7.2,"axes.spines.top":False,"axes.spines.right":False,"axes.linewidth":.65,"pdf.fonttype":42,"svg.fonttype":"none","legend.frameon":False,"savefig.facecolor":"white"})

def read_csv(name):
    with (INP/name).open(newline="",encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))

def write_csv(path, records):
    with path.open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(records[0].keys())); w.writeheader(); w.writerows(records)

def finite_number(x):
    try:
        z=float(x)
        return z if math.isfinite(z) else math.nan
    except (TypeError,ValueError):
        return math.nan

def export_page(fig, stem):
    fig.savefig(OUT/f"{stem}.svg",bbox_inches="tight",facecolor="white",metadata={"Creator":"Feng et al."})
    fig.savefig(OUT/f"{stem}.pdf",bbox_inches="tight",facecolor="white",metadata={"Creator":"Feng et al.","Producer":"Feng et al."})
    fig.savefig(OUT/f"{stem}.png",dpi=600,bbox_inches="tight",facecolor="white",metadata={"Software":"Feng et al."})

# Supplementary Fig. S1: every species-by-cohort ratio in the training release.
ratio_rows=read_csv("ratio_units_aggregate.csv")
assert len(ratio_rows)==405, f"Expected 405 training ratios, found {len(ratio_rows)}"
cohort_order=["ZhangYF_2020","ZhangXY_2021","GuYY_2017"]
pooled=np.asarray([float(r["ratio"]) for r in ratio_rows],dtype=float)
q1,median,q3=np.quantile(pooled,[.25,.5,.75])
write_csv(SRC/"FigureS1_training_ratios.csv",ratio_rows)
fig1=plt.figure(figsize=(7.2,4.05))
ax=fig1.add_subplot(111)
fig1.suptitle("Supplementary Fig. S1 | Distribution of 405 training ratios",x=.10,y=.98,ha="left",fontsize=11.5,fontweight="bold",color=DARK)
ax.set_xscale("symlog",linthresh=.25,linscale=.65,base=10)
ax.axvspan(q1,q3,color=BLUE,alpha=.09,zorder=0)
ax.axvline(0,color=MID,lw=.8,ls="--",zorder=0)
ax.axvline(1,color="#9AA6AE",lw=.8,ls=":",zorder=0)
ax.axvline(median,color=BLUE,lw=1.0,ls="--",zorder=1)
for i,cohort in enumerate(cohort_order):
    vals=np.asarray([float(r["ratio"]) for r in ratio_rows if r["cohort"]==cohort],dtype=float)
    assert len(vals)==135, f"Expected 135 units for {cohort}, found {len(vals)}"
    # Deterministic vertical offsets separate overlapping observations without changing their x values.
    jitter=((np.arange(len(vals))%13)-6)*.012
    y=2-i
    ax.scatter(vals,np.full(len(vals),y)+jitter,s=10,color=COLORS[cohort],alpha=.5,edgecolor="none",zorder=2)
    ax.scatter([np.median(vals)],[y],s=28,marker="D",facecolor="white",edgecolor=COLORS[cohort],linewidth=.9,zorder=3)
ax.set_yticks([2,1,0],["ZhangYF_2020 · 135 units","ZhangXY_2021 · 135 units","GuYY_2017 · 135 units"],fontsize=6.2)
ax.set_xlim(-30,200); ax.set_ylim(-.45,2.45)
ax.set_xticks([-20,-1,0,.25,1,10,100], ["−20","−1","0","0.25","1","10","100"],fontsize=6)
ax.set_xlabel("Species-level ratio ΔW/ΔX (symlog scale)")
ax.grid(axis="x",color=GRID,lw=.4); ax.set_axisbelow(True)
fig1.subplots_adjust(left=.22,right=.98,top=.82,bottom=.22)
fig1.text(.22,.055,f"Pooled median k={median:.3f}; IQR {q1:.3f}–{q3:.3f}; range {pooled.min():.3f} to {pooled.max():.3f}. Vertical lines: 0 and identity (1); shaded band: pooled IQR.",fontsize=6.1,color=MID)

# Supplementary Fig. S2: all frozen genera, keeping ΔX and ΔW intervals visually separate.
target=read_csv("frozen_target_100_conditional.csv")
assert len(target)==100, f"Expected 100 frozen units, found {len(target)}"
base=[r for r in target if r["family"]==FAMILIES[0]]
genus_order=[r["genus"] for r in base]
assert len(genus_order)==20
by_family={f:[r for r in target if r["family"]==f] for f in FAMILIES}
assert all(len(by_family[f])==20 for f in FAMILIES)
values=[]
for r in target:
    for key in ["delta_x_locked_point","delta_x_locked_lo","delta_x_locked_hi","delta_w_median_clr","delta_w_joint_bootstrap_lo","delta_w_joint_bootstrap_hi"]:
        z=finite_number(r[key])
        if math.isfinite(z): values.append(abs(z))
limit=max(10.0,math.ceil(max(values)/5)*5)
write_fields=["family","genus","n_pairs","delta_x_locked_point","delta_x_locked_lo","delta_x_locked_hi","delta_w_median_clr","delta_w_joint_bootstrap_lo","delta_w_joint_bootstrap_hi","frozen_direction_status"]
write_csv(SRC/"FigureS2_frozen_effects_100.csv",[{k:r[k] for k in write_fields} for r in target])
fig2,axes=plt.subplots(1,5,figsize=(7.2,7.5),sharey=True)
fig2.suptitle("Supplementary Fig. S2 | Frozen discovery points and paired changes by visit",x=.07,y=.98,ha="left",fontsize=12,fontweight="bold",color=DARK)
for j,(ax,fam) in enumerate(zip(axes,FAMILIES)):
    group={r["genus"]:r for r in by_family[fam]}
    for idx,genus in enumerate(genus_order):
        r=group[genus]; y=19-idx
        dx=finite_number(r["delta_x_locked_point"]); xlo=finite_number(r["delta_x_locked_lo"]); xhi=finite_number(r["delta_x_locked_hi"])
        dw=finite_number(r["delta_w_median_clr"]); wlo=finite_number(r["delta_w_joint_bootstrap_lo"]); whi=finite_number(r["delta_w_joint_bootstrap_hi"])
        # Frozen discovery interval and point: open square, gray range; edge triangles mark unbounded/clipped limits.
        left=-limit if not math.isfinite(xlo) else max(-limit,xlo)
        right=limit if not math.isfinite(xhi) else min(limit,xhi)
        ax.hlines(y+.16,left,right,color="#9AA6AE",lw=.65,zorder=1)
        if not math.isfinite(xlo) or xlo < -limit: ax.scatter([-limit],[y+.16],marker="<",s=12,color="#7D8A93",clip_on=False,zorder=2)
        if not math.isfinite(xhi) or xhi > limit: ax.scatter([limit],[y+.16],marker=">",s=12,color="#7D8A93",clip_on=False,zorder=2)
        if math.isfinite(dx) and -limit<=dx<=limit: ax.scatter([dx],[y+.16],marker="s",s=12,facecolor="white",edgecolor=DARK,lw=.65,zorder=3)
        elif math.isfinite(dx): ax.scatter([math.copysign(limit,dx)],[y+.16],marker=">" if dx>0 else "<",s=12,color=DARK,clip_on=False,zorder=3)
        # Paired estimate and 560-unit joint bootstrap interval: filled cohort-colored circle.
        wl=max(-limit,wlo); wr=min(limit,whi)
        ax.hlines(y-.16,wl,wr,color=FCOLOR[fam],lw=.95,zorder=1)
        if wlo < -limit: ax.scatter([-limit],[y-.16],marker="<",s=12,color=FCOLOR[fam],clip_on=False,zorder=2)
        if whi > limit: ax.scatter([limit],[y-.16],marker=">",s=12,color=FCOLOR[fam],clip_on=False,zorder=2)
        if math.isfinite(dw) and -limit<=dw<=limit: ax.scatter([dw],[y-.16],marker="o",s=13,color=FCOLOR[fam],edgecolor="white",lw=.35,zorder=3)
        elif math.isfinite(dw): ax.scatter([math.copysign(limit,dw)],[y-.16],marker=">" if dw>0 else "<",s=12,color=FCOLOR[fam],clip_on=False,zorder=3)
    ax.set_xscale("symlog",linthresh=.5,linscale=.65,base=10)
    ax.set_xlim(-limit,limit); ax.set_ylim(-.65,19.65)
    ax.axvline(0,color=MID,lw=.65,ls="--",zorder=0)
    ax.grid(axis="x",color=GRID,lw=.35); ax.set_axisbelow(True)
    ax.set_title(f"{FLABEL[fam]}\nn = {by_family[fam][0]['n_pairs']} pairs",fontsize=7,fontweight="bold",color=FCOLOR[fam],pad=5)
    ax.set_xticks([-10,-1,0,1,10], ["−10","−1","0","1","10"],fontsize=5.5)
    ax.set_xlabel("CLR (symlog)",fontsize=6)
    if j==0:
        ax.set_yticks(range(20),genus_order[::-1],fontsize=5.1)
        ax.tick_params(axis="y",length=0,pad=3)
    else:
        ax.tick_params(axis="y",left=False,labelleft=False)
handles=[Line2D([0],[0],marker="s",markerfacecolor="white",markeredgecolor=DARK,color="#9AA6AE",lw=.7,markersize=4,label="Frozen ΔX point and released bounds"),Line2D([0],[0],marker="o",markerfacecolor=BLUE,markeredgecolor="white",color=BLUE,lw=.9,markersize=4,label="Median paired ΔW and joint interval")]
fig2.legend(handles=handles,loc="lower center",bbox_to_anchor=(.5,.075),ncol=2,fontsize=6.2,frameon=False)
fig2.text(.07,.025,"Separate ΔX and ΔW intervals are descriptive; their overlap is not a test. Triangles mark interval bounds beyond the displayed range or unbounded discovery limits.\nFig. 2 reports the direct signed ΔX−ΔW contrast.",fontsize=6.1,color=MID)
fig2.subplots_adjust(left=.2,right=.99,top=.88,bottom=.15,wspace=.1)

export_page(fig1,"Supplementary_FigureS1")
export_page(fig2,"Supplementary_FigureS2")
with PdfPages(OUT/"Supplementary_Figures.pdf", metadata={"Creator": "Feng et al.", "Producer": "Feng et al."}) as pdf:
    pdf.savefig(fig1,bbox_inches="tight",facecolor="white")
    pdf.savefig(fig2,bbox_inches="tight",facecolor="white")
plt.close(fig1); plt.close(fig2)
summary=(f"S1 ratios: n={len(pooled)}; median={median:.6f}; Q1={q1:.6f}; Q3={q3:.6f}; min={pooled.min():.6f}; max={pooled.max():.6f}.\n"
         f"S2 frozen effects: {len(target)} units, {len(genus_order)} frozen genera × {len(FAMILIES)} visits.\n"
         "S2 uses released discovery ΔX bounds and released 560-unit joint bootstrap intervals for ΔW; separate intervals are descriptive.\n")
(OUT/"supplementary_summary.txt").write_text(summary,encoding="utf-8")
print(summary,flush=True)
for name in ["Supplementary_Figures.pdf","Supplementary_FigureS1.pdf","Supplementary_FigureS2.pdf","Supplementary_FigureS1.png","Supplementary_FigureS2.png"]:
    p=OUT/name
    print(f"{name}\t{p.stat().st_size}",flush=True)
