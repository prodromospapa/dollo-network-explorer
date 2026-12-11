import json, sys, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Patch
D=sys.argv[1]; P=f"{D}/fold_scaper_n_terminal_and_one_tubulin_q9by12"
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9})
S=json.load(open(f"{P}_summary_confidences_0.json")); F=json.load(open(f"{P}_full_data_0.json"))
ch=np.array(F['token_chain_ids']); nA=(ch=='A').sum(); N=len(ch); pae=np.array(F['pae'])
fig,(a,b)=plt.subplots(1,2,figsize=(9,4.4),dpi=300,gridspec_kw=dict(width_ratios=[1.15,1],wspace=0.15,left=0.02,right=0.93,top=0.80,bottom=0.12))
fig.suptitle("SCAPER N-terminus + β-tubulin: no confident interface (AlphaFold 3, top model)",fontsize=11.5,fontweight="bold",x=0.02,ha="left")
fig.text(0.02,0.875,f"ipTM {S['iptm']:.2f}   ·   pTM SCAPER {S['chain_ptm'][0]:.2f}   ·   pTM β-tubulin {S['chain_ptm'][1]:.2f}   ·   interface considered reliable only at ipTM > 0.8",fontsize=8.5,color="#52514e",ha="left")
a.imshow(plt.imread("plddt.png")); a.axis("off")
a.set_title("Structure (SCAPER coloured by pLDDT)",fontsize=9.5,loc="left")
a.legend(handles=[Patch(fc=c,label=l) for c,l in zip(["#0d57d3","#6acbf1","#fed936","#fd7d4d","#cccccc"],
  ["pLDDT >90","70–90","50–70","<50","β-tubulin"])],loc="lower left",ncol=5,fontsize=7.5,frameon=False,handlelength=1.2,columnspacing=1,bbox_to_anchor=(0,-0.06))
im=b.imshow(pae,cmap="Greens_r",vmin=0,vmax=31.75,interpolation="nearest")
b.axhline(nA-0.5,color="k",lw=0.8); b.axvline(nA-0.5,color="k",lw=0.8)
t=[nA/2,nA+(N-nA)/2]; b.set_xticks(t); b.set_yticks(t)
b.set_xticklabels(["SCAPER","β-tubulin"]); b.set_yticklabels(["SCAPER","β-tubulin"],rotation=90,va="center")
b.tick_params(length=0); [s.set_visible(False) for s in b.spines.values()]
b.text(nA+(N-nA)/2,nA/2,f"inter-chain PAE ≈ {pae[:nA,nA:].mean():.0f} Å",ha="center",va="center",fontsize=8)
cb=fig.colorbar(im,ax=b,fraction=0.046,pad=0.03); cb.set_label("Predicted aligned error (Å)"); cb.outline.set_visible(False)
b.set_title("PAE: relative position of the chains is undetermined",fontsize=9.5,loc="left")
fig.savefig("scaper_tubulin_af3_simple.png",dpi=300); fig.savefig("scaper_tubulin_af3_simple.pdf")
