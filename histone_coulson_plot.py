"""
Coulson plot for a target gene list (Histone.txt).
Format matches CP_v3.py exactly — one row per OG, same wheel style,
same outer stage-colour ring, same label format.

CHANGES vs original:
  1. Only DE paralogs are plotted per wheel (non-DE paralogs are excluded).
     n_total in the label now reflects DE count only.
  2. Saves histone_cpg_input.csv alongside the PDF.
"""

import re, numpy as np, pandas as pd
import matplotlib
matplotlib.rcParams['pdf.fonttype'] = 42
matplotlib.rcParams['ps.fonttype']  = 42
matplotlib.rcParams['font.family']  = 'Helvetica'
import matplotlib.pyplot as plt
from matplotlib.patches import Wedge
from collections import defaultdict

# ── file paths ─────────────────────────────────────────────────────────────────

GENE_LIST_FILE = 'Histone.txt'
DE_FILE        = 'all_data_DE_combined.tsv'
PRESENCE_FILE  = 'coulson_paralogs_presence_matrix.tsv'
OUTPUT_PDF     = 'histone_coulson_plot.pdf'
OUTPUT_CSV     = 'histone_cpg_input.csv'          # ← NEW

# ── constants (identical to CP_v3) ────────────────────────────────────────────

COMPS = [
    'mu_Schizont_vs_mu_Juvenile',
    'mu_Juvenile_vs_mu_Adult',
    'mu_Adult_vs_un_Schizont',
    'un_Schizont_vs_un_Juvenile',
    'un_Juvenile_vs_un_Adult',
    'un_Adult_vs_zl_Zerfall',
    'zl_Zerfall_vs_mu_Schizont',
]
COMP_SHORT = ['μSz/μJv','μJv/μAd','μAd/uSz','uSz/uJv','uJv/uAd','uAd/Zrf','Zrf/μSz']

STAGE_UP_SIGNAL = {
    'μ Schizont':  [('mu_Schizont_vs_mu_Juvenile',  1), ('zl_Zerfall_vs_mu_Schizont',  -1)],
    'μ Juvenile':  [('mu_Juvenile_vs_mu_Adult',      1), ('mu_Schizont_vs_mu_Juvenile', -1)],
    'μ Adult':     [('mu_Adult_vs_un_Schizont',      1), ('mu_Juvenile_vs_mu_Adult',    -1)],
    'un Schizont': [('un_Schizont_vs_un_Juvenile',   1), ('mu_Adult_vs_un_Schizont',    -1)],
    'un Juvenile': [('un_Juvenile_vs_un_Adult',      1), ('un_Schizont_vs_un_Juvenile', -1)],
    'un Adult':    [('un_Adult_vs_zl_Zerfall',       1), ('un_Juvenile_vs_un_Adult',    -1)],
    'Zerfall':     [('un_Adult_vs_zl_Zerfall',      -1), ('zl_Zerfall_vs_mu_Schizont',   1)],
}

STAGE_ORDER  = ['μ Schizont','μ Juvenile','μ Adult','un Schizont','un Juvenile','un Adult','Zerfall']
STAGE_COLORS = {
    'μ Schizont':  '#0D47A1',
    'μ Juvenile':  '#90CAF9',
    'μ Adult':     '#2196F3',
    'un Schizont': '#1B5E20',
    'un Juvenile': '#A8E6A3',
    'un Adult':    '#4CAF50',
    'Zerfall':     '#c51b8a',
}

BG              = '#FFFFFF'
FOCAL_HIGH_COL  = '#D60000'
FOCAL_LOW_COL   = '#0057E7'
NONSTAGE_UP_COL = '#FFB3B3'
NONSTAGE_DN_COL = '#BFD7FF'
NULL_COL        = '#D9D9D9'
TEXT_COL        = '#000000'

N_SEG   = len(COMPS)
SEG_DEG = 360 / N_SEG
GAP_DEG = 1.8

# Presence-matrix column → stage key (for determining "focal stage" of each paralog)
PM_STAGE_COL = {
    'mu_Schizont':  'μ Schizont',
    'un_Schizont':  'un Schizont',
    'mu_Juvenile':  'μ Juvenile',
    'un_Juvenile':  'un Juvenile',
    'mu_Adult':     'μ Adult',
    'un_Adult':     'un Adult',
    'zl_Zerfall':   'Zerfall',
}

# cpg_input.csv stage column headers (matches reference format exactly)
CPG_STAGE_COLS = [
    'Multi Schizont', 'Uni Schizont',
    'Multi Juvenile', 'Uni Juvenile',
    'Multi Adult',    'Uni Adult',
    'Zerfall',
]
# Map presence-matrix column name → cpg_input column name
PM_TO_CPG = {
    'mu_Schizont': 'Multi Schizont',
    'un_Schizont': 'Uni Schizont',
    'mu_Juvenile': 'Multi Juvenile',
    'un_Juvenile': 'Uni Juvenile',
    'mu_Adult':    'Multi Adult',
    'un_Adult':    'Uni Adult',
    'zl_Zerfall':  'Zerfall',
}

# ── load data ──────────────────────────────────────────────────────────────────

with open(GENE_LIST_FILE) as f:
    target_seqs = [l.strip() for l in f if l.strip()]
target_seqs_set = set(target_seqs)

def extract_ct(s):
    m = re.search(r'_(Ct\d+)_', str(s))
    return m.group(1) if m else None

def extract_og(s):
    m = re.search(r'(OG6_\d+)', str(s))
    return m.group(1) if m else None

target_ogs = set(extract_og(s) for s in target_seqs)
target_ogs.discard(None)

de = pd.read_csv(DE_FILE, sep='\t')
de['CtID'] = de['SeqName'].apply(extract_ct)
de_target  = de[de['SeqName'].isin(target_seqs_set)].copy()
de_seqs    = set(de_target['SeqName'].unique())

pm = pd.read_csv(PRESENCE_FILE, sep='\t')
pm_target = pm[pm['OG'].isin(target_ogs) & pm['Gene'].isin(target_seqs_set)].copy()
pm_target['CtID'] = pm_target['Gene'].apply(extract_ct)

# ── profile helpers (identical to CP_v3) ──────────────────────────────────────

def get_profile(ct):
    ct_de = de_target[de_target['CtID'] == ct]
    out = {}
    for comp in COMPS:
        row = ct_de[ct_de['comparison'] == comp]
        if len(row) == 0:                          out[comp] = 0
        elif row['direction'].iloc[0] == 'UP':     out[comp] = 1
        else:                                      out[comp] = -1
    return out

def stage_score(profile, stage):
    return sum(1 for c, exp in STAGE_UP_SIGNAL[stage] if profile.get(c, 0) == exp)

def best_stage(profile):
    scores = {s: stage_score(profile, s) for s in STAGE_ORDER}
    best_s = max(scores, key=scores.get)
    return best_s if scores[best_s] > 0 else None

# ── build entries — one per OG, DE paralogs only ──────────────────────────────
# CHANGE 1: paralogs list is filtered to is_de == True before being stored.
# n_total in the entry now reflects the number of DE paralogs plotted.
# OGs with zero DE paralogs are skipped entirely.

entries_by_stage = defaultdict(list)
csv_rows = []                                      # ← NEW: accumulate CSV data

for og in sorted(target_ogs):
    rows = pm_target[pm_target['OG'] == og]
    if rows.empty:
        continue
    ann           = rows['annotation'].iloc[0]
    n_total_all   = int(rows['n_paralogs'].iloc[0])   # original total from matrix

    # Build full paralog list first (needed for n_de count)
    all_paralogs = []
    for _, row in rows.iterrows():
        ct    = row['CtID']
        is_de = row['Gene'] in de_seqs
        profile = get_profile(ct) if is_de else {c: 0 for c in COMPS}
        # Stage presence for cpg_input: read directly from presence matrix
        stage_presence = {
            cpg_col: ('+' if row.get(pm_col, 0) == 1 else '-')
            for pm_col, cpg_col in PM_TO_CPG.items()
        }
        all_paralogs.append({'ct': ct, 'gene': row['Gene'],
                              'profile': profile, 'is_de': is_de,
                              'stage_presence': stage_presence})

    n_de = sum(p['is_de'] for p in all_paralogs)

    # ── CHANGE 1: keep only DE paralogs for the wheel ─────────────────────────
    de_paralogs = [p for p in all_paralogs if p['is_de']]
    if not de_paralogs:
        continue                                   # skip OGs with no DE paralogs
    # ──────────────────────────────────────────────────────────────────────────

    # Pick focal stage using DE paralogs only
    agg_scores = defaultdict(int)
    for p in de_paralogs:
        for s in STAGE_ORDER:
            agg_scores[s] += stage_score(p['profile'], s)
    focal = max(agg_scores, key=agg_scores.get) if agg_scores else STAGE_ORDER[0]

    # n_total now = number of DE paralogs plotted; label reads "DE_shown/original_total"
    entry = {
        'og_id':        og,
        'og_name':      ann,
        'stage':        focal,
        'paralogs':     de_paralogs,               # DE-only list
        'n_de':         n_de,                      # DE count (= len(de_paralogs))
        'n_total':      n_total_all,               # original total for label denominator
        'ratio':        n_de / n_total_all if n_total_all else 0,
    }
    entries_by_stage[focal].append(entry)

    # ── CHANGE 2: accumulate rows for CSV ─────────────────────────────────────
    og_label = f"{og.replace('OG6_','')} {ann} ({n_de}/{n_total_all})"
    for i, p in enumerate(de_paralogs):
        csv_rows.append({
            'og_label': og_label if i == 0 else '',   # label only on first row
            'ct_id':    p['ct'],
            'gene':     p['gene'],
        } | {stage: p['stage_presence'].get(stage, '-') for stage in CPG_STAGE_COLS})
    csv_rows.append({col: '' for col in ['og_label','ct_id','gene'] + CPG_STAGE_COLS})  # blank separator
    # ──────────────────────────────────────────────────────────────────────────
# ── CHANGE 2: write cpg_input CSV ──────────────────────────────────────────────────
# Header matches reference format exactly:
#   row 0: blank x2, then stage-group names (Schizont x2, Juvenile x2, Adult x2, Zerfall)
#   row 1: all blank
#   row 2: blank x2, then stage column names
#   row 3: all blank
# Then OG blocks: OG label only on first paralog row, blank row between OGs.

CPG_GROUP_HEADER = ['', '', 'Schizont', 'Schizont', 'Juvenile', 'Juvenile',
                    'Adult', 'Adult', 'Zerfall']
CPG_STAGE_HEADER = ['', ''] + CPG_STAGE_COLS

with open(OUTPUT_CSV, 'w') as fh:
    fh.write('\t'.join(CPG_GROUP_HEADER) + '\n')
    fh.write('\t'.join([''] * 9) + '\n')
    fh.write('\t'.join(CPG_STAGE_HEADER) + '\n')
    fh.write('\t'.join([''] * 9) + '\n')
    for r in csv_rows:
        vals = [r.get('og_label', ''), r.get('ct_id', '')] + [r.get(s, '') for s in CPG_STAGE_COLS]
        fh.write('\t'.join(str(v) for v in vals) + '\n')

n_data = sum(1 for r in csv_rows if r.get('ct_id'))
print(f"CSV saved \u2192 {OUTPUT_CSV}  ({n_data} DE paralog rows)")
# ──────────────────────────────────────────────────────────────────────────────

# ── segment colour (identical logic to CP_v3) ──────────────────────────────────

def segment_color(raw_status, stage, seg_idx):
    comp = COMPS[seg_idx]
    expected_signals = {c: exp for c, exp in STAGE_UP_SIGNAL[stage]}
    if raw_status == 0:
        return NULL_COL
    if comp in expected_signals:
        return FOCAL_HIGH_COL if raw_status == expected_signals[comp] else FOCAL_LOW_COL
    else:
        return NONSTAGE_UP_COL if raw_status == 1 else NONSTAGE_DN_COL

# ── draw_wheel (identical to CP_v3) ───────────────────────────────────────────

def draw_wheel(ax, entry, r_in=0.16, r_out=0.46):
    paralogs = entry['paralogs']       # already DE-only
    stage    = entry['stage']
    n_p      = len(paralogs)
    rw       = (r_out - r_in) / n_p

    for si in range(N_SEG):
        t_start = 90 - si * SEG_DEG
        t_end   = t_start - SEG_DEG + GAP_DEG
        for pi, para in enumerate(paralogs):
            ri  = r_in + pi * rw
            ro  = ri + rw - 0.005
            raw = para['profile'].get(COMPS[si], 0)
            col = segment_color(raw, stage, si)
            ax.add_patch(Wedge((0,0), ro, t_end, t_start,
                               width=ro-ri, fc=col, ec=BG, lw=0.5))

    ax.add_patch(Wedge((0,0), r_out+0.07, 0, 360,
                       width=0.055, fc=STAGE_COLORS[stage], ec='none', alpha=0.9))
    ax.add_patch(plt.Circle((0,0), r_in*0.65, color=STAGE_COLORS[stage], zorder=5))

    name = entry['og_name']
    if len(name) > 16:
        mid = name.rfind(' ', 0, 16)
        name = name[:mid] + '\n' + name[mid+1:] if mid > 0 else name[:16]+'\n'+name[16:]
    ax.text(0, -0.62, name, ha='center', va='top',
            fontsize=7.2, color=TEXT_COL,
            multialignment='center', linespacing=1.3)
    # Label: OG_id · DE_plotted/original_total
    ax.text(0, -0.80, f"{entry['og_id'].replace('OG6_','')} · {entry['n_de']}/{entry['n_total']}",
            ha='center', va='top', fontsize=7.5, color='#475569')

    ax.set_xlim(-0.85, 0.85); ax.set_ylim(-0.95, 0.65)
    ax.set_aspect('equal'); ax.axis('off')

def draw_legend_wheel(ax):
    seg_colors = ['#6366F1','#8B5CF6','#A78BFA','#0EA5E9','#06B6D4','#14B8A6','#F59E0B']
    for si, (label, col) in enumerate(zip(COMP_SHORT, seg_colors)):
        t_s = 90 - si * SEG_DEG
        t_e = t_s - SEG_DEG + GAP_DEG
        mid = np.radians((t_s + t_e) / 2)
        ax.add_patch(Wedge((0,0), 0.46, t_e, t_s,
                           width=0.30, fc=col, ec=BG, lw=0.8, alpha=0.85))
        lx, ly = 0.60 * np.cos(mid), 0.60 * np.sin(mid)
        ax.text(lx, ly, label, ha='center', va='center',
                fontsize=7.5, color='white', fontweight='bold')
    ax.add_patch(plt.Circle((0,0), 0.16, color='#1E293B', zorder=5))
    ax.text(0, 0, 'COMPS', ha='center', va='center',
            fontsize=7.5, color='#64748B')
    ax.set_xlim(-1.1, 1.1); ax.set_ylim(-1.1, 1.1)
    ax.set_aspect('equal'); ax.axis('off')

# ── figure layout (identical structure to CP_v3) ──────────────────────────────

by_stage = defaultdict(list)
for stage in STAGE_ORDER:
    by_stage[stage] = entries_by_stage.get(stage, [])

MAX_COLS = max((len(by_stage[s]) for s in STAGE_ORDER), default=1)
N_ROWS   = len(STAGE_ORDER)
CELL_W, CELL_H = 1.45, 1.65
LEFT_PAD, RIGHT_PAD, TOP_PAD, BOT_PAD = 1.3, 0.3, 0.7, 1.2

FIG_W = LEFT_PAD + MAX_COLS * CELL_W + RIGHT_PAD
FIG_H = TOP_PAD + N_ROWS * CELL_H + BOT_PAD

fig = plt.figure(figsize=(FIG_W, FIG_H), facecolor=BG)

def to_frac_x(px): return px / FIG_W
def to_frac_y(py): return py / FIG_H

cell_w_f  = CELL_W / FIG_W
cell_h_f  = CELL_H / FIG_H
left_f    = LEFT_PAD / FIG_W
top_start = 1 - TOP_PAD / FIG_H

for row_i, stage in enumerate(STAGE_ORDER):
    entries  = by_stage[stage]
    y_centre = top_start - (row_i + 0.5) * cell_h_f

    ax_lbl = fig.add_axes([0.0, y_centre - cell_h_f*0.4,
                            to_frac_x(LEFT_PAD - 0.08), cell_h_f*0.8])
    ax_lbl.set_facecolor(BG); ax_lbl.axis('off')
    ax_lbl.text(0.98, 0.5, stage, transform=ax_lbl.transAxes,
                ha='right', va='center', fontsize=9,
                color=STAGE_COLORS[stage], fontweight='bold')

    for col_i, entry in enumerate(entries):
        x_left = left_f + col_i * cell_w_f
        ax = fig.add_axes([x_left, y_centre - cell_h_f*0.47,
                           cell_w_f*0.92, cell_h_f*0.92], facecolor=BG)
        draw_wheel(ax, entry)

# ── legend (identical to CP_v3) ───────────────────────────────────────────────

bot_y      = (BOT_PAD * 0.55) / FIG_H
wheel_size = min(BOT_PAD * 0.80 / FIG_H, to_frac_x(1.4))

ax_lw = fig.add_axes([to_frac_x(0.15), bot_y - wheel_size*0.5,
                      wheel_size * FIG_H/FIG_W, wheel_size])
draw_legend_wheel(ax_lw)

key_x = to_frac_x(LEFT_PAD + 1.2)
key_y = (BOT_PAD * 0.88) / FIG_H

items = [
    (FOCAL_HIGH_COL,  'HIGH in focal stage'),
    (FOCAL_LOW_COL,   'LOW in focal stage'),
    (NONSTAGE_UP_COL, 'UP in non-stage comparison'),
    (NONSTAGE_DN_COL, 'DOWN in non-stage comparison'),
    (NULL_COL,        'Not DE'),
]
for i, (col, lbl) in enumerate(items):
    dy = i * 0.042
    ax_k = fig.add_axes([key_x, key_y - dy, to_frac_x(0.22), 0.024])
    ax_k.set_facecolor(col)
    ax_k.set_xticks([]); ax_k.set_yticks([])
    for sp in ax_k.spines.values():
        sp.set_visible(True); sp.set_edgecolor('#334155'); sp.set_linewidth(0.5)
    fig.text(key_x + to_frac_x(0.28), key_y - dy + 0.012, lbl,
             ha='left', va='center', fontsize=7.5, color=TEXT_COL)

fig.text(key_x, key_y - len(items)*0.042 - 0.01,
         'Rings: inner → outer = DE paralog 1 → N\n'
         'Segments clockwise from top = comparison order\n'
         'Label: OG_id · DE paralogs/total paralogs',
         ha='left', va='top', fontsize=7.8, color='#475569', linespacing=1.5)

# ── title ──────────────────────────────────────────────────────────────────────

fig.text(0.5, 0.995,
         'Coulson Plot — Histone gene families',
         ha='center', va='top', fontsize=11.5, color=TEXT_COL)
fig.text(0.5, 0.973,
         'Target list: Histone.txt  ·  '
         'DE paralogs only shown; coloured by focal stage  ·  '
         'Focal stage assigned by maximum aggregate stage-signal score',
         ha='center', va='top', fontsize=7.2, color='#475569')

plt.savefig(OUTPUT_PDF,
            format='pdf', bbox_inches='tight', facecolor=BG,
            backend='pdf')
print(f"PDF saved → {OUTPUT_PDF}")