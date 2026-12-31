import json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

D = 'D:/tmp/audit_b/coloc'
OUT = 'D:/2026.12/衰弱的转变与糖尿病足/手稿B/投稿包_Archives_of_Gerontology_and_Geriatrics/figures/fig4_colocalization_hla.png'
d = json.load(open(os.path.join(D, 'coloc_results.json'), encoding='utf-8'))
pts = d['plot_data']
LO, HI = 32560000, 32880000
sel = [p for p in pts if LO <= p['pos37'] <= HI]
x = np.array([p['pos37']/1e6 for p in sel])
y1 = np.array([p['logp1'] for p in sel])
y2 = np.array([p['logp2'] for p in sel])
key = {'rs9275160': 'rs9275160 (FI lead)', 'rs9273344': 'rs9273344 (shared)',
       'rs9273364': 'rs9273364 (DPAD lead)', 'rs35117964': 'rs35117964'}

plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False,
                     'figure.dpi': 220, 'savefig.dpi': 220})
fig, axes = plt.subplots(2, 1, figsize=(7.6, 5.4), sharex=True)
for ax, y, col, lab in zip(axes, [y1, y2], ['#1f6fb2', '#c0392b'],
                           ['Frailty index (GCST90020053)', 'DPAD (FinnGen R7)']):
    ax.scatter(x, y, s=7, color=col, alpha=0.65, edgecolors='none')
    ax.set_ylabel(r'$-\log_{10}P$')
    ax.text(0.012, 0.90, lab, transform=ax.transAxes, color=col, fontweight='bold', fontsize=9)
    ax.axhline(7.301, color='#999999', lw=0.7, ls='--')
    ax.set_ylim(0, max(y.max(), 32) * 1.12)
    for rs, tag in key.items():
        p = next((q for q in sel if q['rsid'] == rs), None)
        if p is None: continue
        px, py = p['pos37']/1e6, p['logp1'] if lab.startswith('Frailty') else p['logp2']
        ax.scatter([px], [py], s=34, color='#111111', marker='D', zorder=5)
        off = {'rs9273344': (-18, 16), 'rs9275160': (22, 6),
               'rs9273364': (0, 8), 'rs35117964': (0, 8)}[rs]
        ax.annotate(tag, (px, py), xytext=off, textcoords='offset points',
                    ha='center', fontsize=7.2, fontweight='bold')
axes[0].set_title('HLA-DQB1/DRB1 regional association and coloc (PP.H3=1.000, PP.H4≈0)')
axes[1].set_xlabel('Chromosome 6 position (Mb, GRCh38)')
axes[1].set_xlim(LO/1e6, HI/1e6)
fig.tight_layout()
fig.savefig(OUT)
print('saved', OUT)
