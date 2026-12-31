import csv, json, math, os
from collections import defaultdict
import numpy as np
from scipy.stats import norm

D = 'D:/tmp/audit_b/coloc'
FI = os.path.join(D, 'fi_chr6_hla_grch37.tsv')
DPAD = os.path.join(D, 'dpad_chr6_hla_grch38.tsv')
OUT = os.path.join(D, 'coloc_results.json')
REGION = 'chr6:32,152,620-33,052,620 (GRCh37); chr6:32,184,843-33,184,843 (GRCh38)'

comp = str.maketrans('ACGT', 'TGCA')
def rc(s): return s.translate(comp)

# ---------- load FI (GRCh37, harmonised) ----------
fi = {}
with open(FI, encoding='utf-8') as fh:
    r = csv.DictReader(fh, delimiter='\t')
    for x in r:
        rs = x['hm_rsid']
        if not rs or rs == '.': continue
        try:
            b = float(x['hm_beta']); p = float(x['p_value']); se = float(x['standard_error'])
        except (ValueError, KeyError):
            continue
        if not np.isfinite(b) or not np.isfinite(se) or se <= 0: continue
        ea = x['hm_effect_allele'].upper(); oa = x['hm_other_allele'].upper()
        fi[rs] = dict(rsid=rs, pos37=int(x['hm_pos']), ea=ea, oa=oa, beta=b, se=se,
                      p=p, eaf=float(x['hm_effect_allele_frequency']))

# ---------- load DPAD (GRCh38, FinnGen) ----------
dpad_by_rs = defaultdict(list)
with open(DPAD, encoding='utf-8') as fh:
    r = csv.DictReader(fh, delimiter='\t')
    for x in r:
        rsids = x['rsids'].split(';') if ';' in x['rsids'] else x['rsids'].split(',')
        try:
            b = float(x['beta']); se = float(x['sebeta']); p = float(x['pval'])
        except (ValueError, KeyError):
            continue
        if not np.isfinite(b) or not np.isfinite(se) or se <= 0: continue
        rec = dict(pos38=int(x['pos']), ref=x['ref'].upper(), alt=x['alt'].upper(),
                   beta=b, se=se, p=p, eaf=float(x['af_alt']), gene=x.get('nearest_genes',''))
        for rs in rsids:
            rs = rs.strip()
            if rs.startswith('rs'): dpad_by_rs[rs].append(rec)

# ---------- harmonise by rsid, orient to FI effect allele ----------
matched, dropped = [], defaultdict(int)
for rs, f in fi.items():
    for d in dpad_by_rs.get(rs, []):
        if abs(d['pos38'] - f['pos37']) > 100000:
            dropped['coord_mismatch'] += 1
            continue
        ea, oa = f['ea'], f['oa']
        ref, alt = d['ref'], d['alt']
        if ref == oa and alt == ea:
            flip = 1
        elif ref == ea and alt == oa:
            flip = -1
        elif rc(ref) == oa and rc(alt) == ea:
            flip = 1
        elif rc(ref) == ea and rc(alt) == oa:
            flip = -1
        else:
            dropped['allele_mismatch'] += 1
            continue
        palindromic = (ea == rc(oa))
        matched.append(dict(rsid=rs, pos37=f['pos37'], pos38=d['pos38'], ea=ea, oa=oa,
                            b1=f['beta'], se1=f['se'], p1=f['p'], eaf1=f['eaf'],
                            b2=flip*d['beta'], se2=d['se'], p2=d['p'],
                            eaf2=d['eaf'] if flip==1 else 1-d['eaf'],
                            gene=d['gene'], palindromic=palindromic))
        break

# deduplicate by rsid (keep strongest FI p)
best = {}
for m in matched:
    if m['rsid'] not in best or m['p1'] < best[m['rsid']]['p1']:
        best[m['rsid']] = m
snps = sorted(best.values(), key=lambda x: x['pos37'])
# exclude palindromic with discordant EAF (>0.2 difference) as ambiguous strand
clean = [m for m in snps if not (m['palindromic'] and abs(m['eaf1']-m['eaf2']) > 0.2)]
dropped['palindromic_eaf'] = len(snps) - len(clean)
print('FI region SNPs:', len(fi), 'DPAD rsid keys:', len(dpad_by_rs),
      'harmonised:', len(snps), 'clean:', len(clean), 'dropped:', dict(dropped))

# ---------- coloc (exact coloc::approx.bf.estimates + combine.abf) ----------
def logsum(x):
    x = np.asarray(x, dtype=float)
    m = x.max()
    return m + math.log(np.sum(np.exp(x - m)))

def logdiff(a, b):
    m = max(a, b)
    return m + math.log(max(math.exp(a - m) - math.exp(b - m), 0.0))

def labf(b, se, sd_prior):
    z2 = (b / se) ** 2
    V = se ** 2
    r = sd_prior ** 2 / (sd_prior ** 2 + V)
    return 0.5 * (math.log(1 - r) + r * z2)

def coloc_pp(l1, l2, p1=1e-4, p2=1e-4, p12=1e-6):
    l1, l2 = np.asarray(l1), np.asarray(l2)
    lsum = l1 + l2
    lH0 = 0.0
    lH1 = math.log(p1) + logsum(l1)
    lH2 = math.log(p2) + logsum(l2)
    lH3 = math.log(p1) + math.log(p2) + logdiff(logsum(l1) + logsum(l2), logsum(lsum))
    lH4 = math.log(p12) + logsum(lsum)
    all_l = np.array([lH0, lH1, lH2, lH3, lH4])
    pp = np.exp(all_l - logsum(all_l))
    return dict(zip(['PP.H0','PP.H1','PP.H2','PP.H3','PP.H4'], [float(v) for v in pp]))

# default coloc priors: quant sd.prior = 0.15*sdY, cc sd.prior = 0.2
configs = [
    dict(name='default_coloc', sd1=0.15, sd2=0.20, window=500000),
    dict(name='sd1_0.05_sd2_0.10', sd1=0.05, sd2=0.10, window=500000),
    dict(name='sd1_0.30_sd2_0.40', sd1=0.30, sd2=0.40, window=500000),
    dict(name='window_100kb', sd1=0.15, sd2=0.20, window=100000),
    dict(name='window_1Mb', sd1=0.15, sd2=0.20, window=1000000),
]
results = {}
for c in configs:
    # centre on rs9275160 GRCh37 pos
    sub = [m for m in clean if abs(m['pos37'] - 32652620) <= c['window']]
    l1 = np.array([labf(m['b1'], m['se1'], c['sd1']) for m in sub])
    l2 = np.array([labf(m['b2'], m['se2'], c['sd2']) for m in sub])
    pp = coloc_pp(l1, l2)
    pp['n_snps'] = len(sub)
    pp['config'] = c
    top = sorted(range(len(sub)), key=lambda i: l1[i]+l2[i], reverse=True)[:8]
    pp['top_joint_snps'] = [dict(rsid=sub[i]['rsid'], pos37=sub[i]['pos37'], pos38=sub[i]['pos38'],
                                 p1=sub[i]['p1'], p2=sub[i]['p2'], lABF1=float(l1[i]), lABF2=float(l2[i]),
                                 joint_lABF=float(l1[i]+l2[i]), ea=sub[i]['ea'], gene=sub[i]['gene'])
                            for i in top]
    results[c['name']] = pp
    print(c['name'], 'n=', len(sub), {k: round(v,4) for k,v in pp.items() if k.startswith('PP.')})

# key loci details
key = {rs: next((m for m in clean if m['rsid']==rs), None) for rs in ['rs9275160','rs9273364']}
# region plot data (default 500kb)
sub = [m for m in clean if abs(m['pos37']-32652620) <= 500000]
l1 = np.array([labf(m['b1'], m['se1'], 0.15) for m in sub])
l2 = np.array([labf(m['b2'], m['se2'], 0.20) for m in sub])
plot = [dict(rsid=m['rsid'], pos37=m['pos37'], logp1=-math.log10(max(m['p1'],1e-300)),
             logp2=-math.log10(max(m['p2'],1e-300)), joint=float(l1[i]+l2[i]))
        for i,m in enumerate(sub)]

out = dict(region=REGION, n_fi=len(fi), n_dpad_rsids=len(dpad_by_rs),
           n_harmonised=len(snps), n_clean=len(clean), dropped=dict(dropped),
           priors=dict(p1=1e-4, p2=1e-4, p12=1e-6, sd_prior_quant=0.15, sd_prior_cc=0.20),
           key_loci=key, results=results, plot_data=plot)
with open(OUT,'w',encoding='utf-8') as fh: json.dump(out, fh, ensure_ascii=False, indent=1)
print('wrote', OUT)
