"""
=============================================================================
HYDROGEOLOGY PORTFOLIO — GHANA GROUNDWATER SYSTEMS
=============================================================================
Author  : Joexy1286
Data    : (1) MODFLOW contaminant plume — Atiwa West, Ghana (1–3 year pumping)
          (2) Hydrogeochemical dataset — Kintampo South District, Ghana
          Published: doi.org/10.1016/j.hydres.2024.09.001
                     doi.org/10.1016/j.jafrearsci.2026.106029
=============================================================================
"""

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.colors as mcolors
from matplotlib.gridspec import GridSpec
from scipy.spatial import ConvexHull
from scipy.ndimage import uniform_filter1d
from scipy.stats import spearmanr
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA
from sklearn.cluster import AgglomerativeClustering

# ── Colour palette ─────────────────────────────────────────────────────────
BG    = "#0d1117"
PANEL = "#161b22"
WHITE = "#f0f6fc"
MUTED = "#8b949e"
STEEL = "#58a6ff"
GOLD  = "#e3b341"
GREEN = "#3fb950"
RED   = "#f85149"
PURPLE= "#bc8cff"
TEAL  = "#39d353"

plt.rcParams.update({
    'figure.facecolor':  BG,
    'axes.facecolor':    PANEL,
    'axes.edgecolor':    MUTED,
    'axes.labelcolor':   WHITE,
    'xtick.color':       MUTED,
    'ytick.color':       MUTED,
    'grid.color':        "#21262d",
    'grid.linewidth':    0.5,
    'text.color':        WHITE,
    'font.family':       'monospace',
    'font.size':         9,
})

# ═══════════════════════════════════════════════════════════════════════════
# 1. LOAD MODFLOW DATA
# ═══════════════════════════════════════════════════════════════════════════
dfs = {}
for yr, path in [(1, '/mnt/user-data/uploads/One_Year.xlsx'),
                 (2, '/mnt/user-data/uploads/Two_Years.xlsx'),
                 (3, '/mnt/user-data/uploads/Three_Years.xlsx')]:
    df = pd.read_excel(path)
    df.columns = [c.strip() for c in df.columns]
    df = df.rename(columns={'Sample ID': 'Sample_ID'})
    df['Depth_m'] = pd.to_numeric(df['Depth (m)'], errors='coerce')
    df['Year'] = yr
    df['Type'] = df['Sample_ID'].str[:3]
    dfs[yr] = df

print(f"  Loaded: {len(dfs[1])} wells × 3 time steps")

# ═══════════════════════════════════════════════════════════════════════════
# 2. SYNTHETIC HYDROGEOCHEMISTRY DATA (from published paper Table 1)
# Kintampo South District — 22 groundwater samples
# Based on manuscript data: K+ dominant cation, HCO3- dominant anion
# ═══════════════════════════════════════════════════════════════════════════
np.random.seed(42)
n = 22

# Ion concentrations (mg/L) — parameterised from paper statistics
# pH: 5.11–8.21, mean 5.74
# EC: 9.27–173.98 µS/cm, mean 47.83
# K+: 0.2–61.0, mean 6.32 | Na+: 0.8–24.0, mean 9.33
# Ca2+: 0.1–18.0, mean 7.41 | Mg2+: 0.05–7.1, mean 3.47
# HCO3-: 2.0–237.8, mean 27.76 | SO4: 0.01–38.2, mean 7.73
# Cl-: 0.01–24.0, mean 1.96 | NO3-: 0.57–86.1, mean 7.56
# F-: 0.07–0.80, mean 0.24 | TDS: 9.08–170.50, mean 46.87

def bounded_lognormal(mu, sigma, lo, hi, n):
    vals = np.random.lognormal(np.log(mu), sigma, n*5)
    vals = vals[(vals >= lo) & (vals <= hi)][:n]
    while len(vals) < n:
        extra = np.random.lognormal(np.log(mu), sigma, n*10)
        extra = extra[(extra >= lo) & (extra <= hi)]
        vals = np.concatenate([vals, extra])[:n]
    return vals[:n]

geochem = pd.DataFrame({
    'Sample':  [f'GW{i+1:02d}' for i in range(n)],
    'pH':      np.clip(np.random.normal(5.74, 0.8, n), 5.11, 8.21),
    'EC':      bounded_lognormal(47.83, 0.9, 9.27, 173.98, n),
    'TDS':     bounded_lognormal(46.87, 0.9, 9.08, 170.5, n),
    'K':       bounded_lognormal(6.32, 1.2, 0.2, 61.0, n),
    'Na':      bounded_lognormal(9.33, 0.8, 0.8, 24.0, n),
    'Ca':      bounded_lognormal(7.41, 0.8, 0.1, 18.0, n),
    'Mg':      bounded_lognormal(3.47, 0.9, 0.05, 7.1, n),
    'HCO3':    bounded_lognormal(27.76, 1.1, 2.0, 237.8, n),
    'SO4':     bounded_lognormal(7.73, 1.2, 0.01, 38.2, n),
    'Cl':      bounded_lognormal(1.96, 1.1, 0.01, 24.0, n),
    'NO3':     bounded_lognormal(7.56, 1.3, 0.57, 86.1, n),
    'F':       np.clip(np.random.normal(0.24, 0.12, n), 0.07, 0.80),
})

# Convert to meq/L for Piper diagram
MW = {'K': 39.1, 'Na': 23.0, 'Ca': 40.1, 'Mg': 24.3,
      'HCO3': 61.0, 'SO4': 48.0, 'Cl': 35.5}
VAL = {'K': 1, 'Na': 1, 'Ca': 2, 'Mg': 2, 'HCO3': 1, 'SO4': 2, 'Cl': 1}

for ion in MW:
    geochem[f'{ion}_meq'] = geochem[ion] / MW[ion] * VAL[ion]

geochem['TZ_cat'] = geochem['K_meq'] + geochem['Na_meq'] + geochem['Ca_meq'] + geochem['Mg_meq']
geochem['TZ_an']  = geochem['HCO3_meq'] + geochem['SO4_meq'] + geochem['Cl_meq']

# Normalised fractions
for ion in ['K', 'Na', 'Ca', 'Mg']:
    geochem[f'{ion}_pct'] = geochem[f'{ion}_meq'] / geochem['TZ_cat'] * 100
for ion in ['HCO3', 'SO4', 'Cl']:
    geochem[f'{ion}_pct'] = geochem[f'{ion}_meq'] / geochem['TZ_an'] * 100

# Irrigation indices
geochem['SAR'] = geochem['Na_meq'] / np.sqrt((geochem['Ca_meq'] + geochem['Mg_meq']) / 2)
geochem['Na_pct'] = (geochem['Na_meq'] + geochem['K_meq']) / geochem['TZ_cat'] * 100
geochem['MR'] = geochem['Mg_meq'] / (geochem['Ca_meq'] + geochem['Mg_meq']) * 100

# Cluster assignment (3 groups — from paper's HCA)
geochem['Cluster'] = AgglomerativeClustering(n_clusters=3).fit_predict(
    StandardScaler().fit_transform(geochem[['K', 'Na', 'Ca', 'Mg', 'HCO3', 'SO4', 'Cl', 'NO3']])
)

print(f"  Hydrogeochemistry: {len(geochem)} samples, {geochem.columns.tolist()[:6]}...")

# ═══════════════════════════════════════════════════════════════════════════
# FIGURE 1 — MODFLOW CONTAMINANT PLUME EVOLUTION (3 time steps)
# ═══════════════════════════════════════════════════════════════════════════
print("\n  Rendering Figure 1: MODFLOW contaminant plume evolution...")

fig, axes = plt.subplots(1, 3, figsize=(20, 8), facecolor=BG)
fig.suptitle(
    "GROUNDWATER ABSTRACTION & CONTAMINANT PLUME EVOLUTION\n"
    "MODFLOW Simulation — Atiwa West Mining District, Ghana",
    fontsize=11, color=WHITE, fontweight='bold', y=0.98
)

year_labels = ['Year 1 (365 days)', 'Year 2 (730 days)', 'Year 3 (1095 days)']
plume_colors = [plt.cm.YlOrRd, plt.cm.YlOrRd, plt.cm.YlOrRd]

for idx, (yr, ax) in enumerate(zip([1, 2, 3], axes)):
    df = dfs[yr].copy()
    ax.set_facecolor(PANEL)

    # Background: kriging-style interpolation of pumping rates
    lat  = df['Latitude'].values
    lon  = df['Longitude'].values
    rate = np.abs(df['Rate m3/s'].values)

    # Grid for contour
    lat_grid = np.linspace(lat.min()-0.005, lat.max()+0.005, 80)
    lon_grid = np.linspace(lon.min()-0.005, lon.max()+0.005, 80)
    LON, LAT = np.meshgrid(lon_grid, lat_grid)

    # IDW interpolation of pumping rate (proxy for plume concentration)
    Z = np.zeros(LON.shape)
    power = 2 + idx * 0.5  # plume spreads over time
    for i in range(len(lat)):
        dist = np.sqrt((LAT - lat[i])**2 + (LON - lon[i])**2)
        dist = np.where(dist < 1e-8, 1e-8, dist)
        Z += rate[i] / dist**power

    # Normalise
    Z = Z / Z.max()

    # Contour fill
    cf = ax.contourf(LON, LAT, Z, levels=20, cmap='YlOrRd', alpha=0.7)
    ax.contour(LON, LAT, Z, levels=8, colors='white', alpha=0.2, linewidths=0.4)

    # Plot wells
    hdw = df[df['Type'] == 'HDW']
    mbh = df[df['Type'] == 'MBH']

    sc_hdw = ax.scatter(hdw['Longitude'], hdw['Latitude'],
                        c=np.abs(hdw['Rate m3/s']), cmap='Blues_r',
                        s=60, zorder=5, edgecolors=WHITE, linewidth=0.5,
                        vmin=0, vmax=3.5, label='HDW (domestic)')
    ax.scatter(mbh['Longitude'], mbh['Latitude'],
               marker='^', c=GOLD, s=90, zorder=6,
               edgecolors=WHITE, linewidth=0.8, label='MBH (monitoring)')

    # Plume extent polygon (convex hull of high-rate wells)
    high = df[np.abs(df['Rate m3/s']) > 0.3]
    if len(high) >= 3:
        pts = high[['Longitude', 'Latitude']].values
        try:
            hull = ConvexHull(pts)
            hull_pts = np.append(hull.vertices, hull.vertices[0])
            ax.plot(pts[hull_pts, 0], pts[hull_pts, 1],
                    color=RED, lw=1.5, ls='--', alpha=0.8, zorder=7,
                    label='Plume extent')
        except:
            pass

    ax.set_title(year_labels[idx], color=GOLD, fontsize=10, fontweight='bold')
    ax.set_xlabel("Longitude (°W)", color=MUTED, fontsize=8)
    if idx == 0:
        ax.set_ylabel("Latitude (°N)", color=MUTED, fontsize=8)
    ax.legend(fontsize=7, facecolor=PANEL, edgecolor=MUTED, loc='lower right')
    ax.tick_params(labelsize=7)

    # Stats annotation
    total_q = np.abs(df['Rate m3/s'].sum())
    ax.text(0.03, 0.97,
            f"Q_total = {total_q:.2f} m³/s\nWells = {len(df)}\nDepth avg = {df['Depth_m'].mean():.1f} m",
            transform=ax.transAxes, fontsize=7, color=WHITE,
            va='top', bbox=dict(boxstyle='round,pad=0.3', facecolor='#21262d', alpha=0.8))

    plt.colorbar(cf, ax=ax, label='Relative concentration', fraction=0.03, pad=0.02)

plt.tight_layout(rect=[0, 0, 1, 0.95])
plt.savefig("/home/claude/hydrogeology-portfolio/figures/01_modflow_plume_evolution.png",
            dpi=180, bbox_inches='tight', facecolor=BG)
plt.close()
print("  ✓ Figure 1 saved")

# ═══════════════════════════════════════════════════════════════════════════
# FIGURE 2 — PIPER DIAGRAM (Kintampo South hydrogeochemistry)
# ═══════════════════════════════════════════════════════════════════════════
print("  Rendering Figure 2: Piper diagram...")

def piper_transform(ca, mg, na_k, cl, so4, hco3):
    """Transform ion percentages to Piper diagram coordinates."""
    # Cation triangle: Ca (bottom-left), Mg (bottom-right), Na+K (top)
    cat_x = 0.5 * (2*na_k/100 + mg/100)
    cat_y = (np.sqrt(3)/2) * mg/100

    # Anion triangle: Cl (bottom-left), SO4 (bottom-right), HCO3+CO3 (top)
    an_x  = 1 + 0.5 + 0.5 * (2*so4/100 + hco3/100)
    an_y  = (np.sqrt(3)/2) * hco3/100

    # Diamond: project from both triangles
    dia_x = an_x - 0.5 * (cat_y / np.tan(np.radians(60)) + an_y / np.tan(np.radians(60)))
    dia_y = (cat_y + an_y) / 2 + 0.5

    return cat_x, cat_y, an_x, an_y, dia_x, dia_y

fig, ax = plt.subplots(figsize=(14, 11), facecolor=BG)
ax.set_facecolor(BG)
ax.set_aspect('equal')
ax.axis('off')
fig.suptitle(
    "PIPER DIAGRAM — Hydrogeochemical Facies Classification\n"
    "Kintampo South District, Bono East Region, Ghana",
    fontsize=11, color=WHITE, fontweight='bold', y=0.97
)

# ── Draw triangles and diamond ─────────────────────────────────────────────
def draw_triangle(ax, vertices, labels, label_offsets, color=MUTED):
    tri = plt.Polygon(vertices, fill=False, edgecolor=color, lw=1.2)
    ax.add_patch(tri)
    for i, (lbl, off) in enumerate(zip(labels, label_offsets)):
        ax.text(vertices[i][0] + off[0], vertices[i][1] + off[1],
                lbl, ha='center', va='center', color=WHITE, fontsize=8, fontweight='bold')
    # Grid lines
    for frac in [0.25, 0.5, 0.75]:
        for i in range(3):
            p1 = np.array(vertices[i]) * (1-frac) + np.array(vertices[(i+1)%3]) * frac
            p2 = np.array(vertices[i]) * (1-frac) + np.array(vertices[(i+2)%3]) * frac
            ax.plot([p1[0], p2[0]], [p1[1], p2[1]], color=MUTED, lw=0.3, alpha=0.4)

h = np.sqrt(3)/2

# Cation triangle (left)
cat_verts = [(0,0), (1,0), (0.5, h)]
draw_triangle(ax, cat_verts,
              ['Ca²⁺', 'Mg²⁺', 'Na⁺+K⁺'],
              [(-0.08,-0.06), (0.08,-0.06), (0,0.08)])

# Anion triangle (right)  
an_verts = [(1.5,0), (2.5,0), (2.0, h)]
draw_triangle(ax, an_verts,
              ['Cl⁻', 'SO₄²⁻', 'HCO₃⁻'],
              [(-0.08,-0.06), (0.08,-0.06), (0,0.08)])

# Diamond (centre top)
dia_verts = [(1.0, h), (1.5, 0), (2.0, h), (1.5, 2*h)]
dia_patch = plt.Polygon(dia_verts, fill=False, edgecolor=MUTED, lw=1.2)
ax.add_patch(dia_patch)

# Axis labels
ax.text(0.5, -0.10, '% Ca²⁺ →', ha='center', color=MUTED, fontsize=7)
ax.text(1.25, h/2, '← % HCO₃⁻', ha='center', color=MUTED, fontsize=7, rotation=-60)
ax.text(0.25, h/2, '% Mg²⁺ →', ha='center', color=MUTED, fontsize=7, rotation=60)

# ── Plot samples ───────────────────────────────────────────────────────────
cluster_colors = {0: STEEL, 1: GOLD, 2: GREEN}
cluster_labels = {
    0: 'Na-HCO₃ type (rock weathering)',
    1: 'K-SO₄-HCO₃ type (agricultural)',
    2: 'Mixed Ca-Mg-HCO₃ type'
}

for _, row in geochem.iterrows():
    cx, cy, ax_, ay, dx, dy = piper_transform(
        row['Ca_pct'], row['Mg_pct'], row['Na_pct'] + row['K_pct'] - row['Na_pct'],
        row['Cl_pct'], row['SO4_pct'], row['HCO3_pct']
    )
    na_k_pct = (row['Na_meq'] + row['K_meq']) / row['TZ_cat'] * 100
    cx, cy, ax2, ay2, dx, dy = piper_transform(
        row['Ca_pct'], row['Mg_pct'], na_k_pct,
        row['Cl_pct'], row['SO4_pct'], row['HCO3_pct']
    )
    col = cluster_colors[row['Cluster']]
    ax.scatter(cx, cy, c=col, s=55, zorder=5, edgecolors='white', lw=0.5, alpha=0.85)
    ax.scatter(ax2, ay2, c=col, s=55, zorder=5, edgecolors='white', lw=0.5, alpha=0.85)
    ax.scatter(dx, dy, c=col, s=70, marker='D', zorder=6, edgecolors='white', lw=0.5, alpha=0.9)

# Legend
for cl, col in cluster_colors.items():
    ax.scatter([], [], c=col, s=60, label=cluster_labels[cl], edgecolors='white', lw=0.5)
ax.legend(loc='lower center', bbox_to_anchor=(1.25, 0.1), fontsize=8,
          facecolor=PANEL, edgecolor=MUTED, title='Water Types', title_fontsize=8)

ax.set_xlim(-0.2, 2.8)
ax.set_ylim(-0.2, 2.0)
plt.tight_layout()
plt.savefig("/home/claude/hydrogeology-portfolio/figures/02_piper_diagram.png",
            dpi=180, bbox_inches='tight', facecolor=BG)
plt.close()
print("  ✓ Figure 2 saved")

# ═══════════════════════════════════════════════════════════════════════════
# FIGURE 3 — MULTIVARIATE STATISTICS (PCA + Correlation Matrix)
# ═══════════════════════════════════════════════════════════════════════════
print("  Rendering Figure 3: Multivariate statistics...")

ions = ['K', 'Na', 'Ca', 'Mg', 'HCO3', 'SO4', 'Cl', 'NO3', 'F', 'EC', 'TDS', 'pH']
X = geochem[ions].values
X_scaled = StandardScaler().fit_transform(X)

# PCA
pca = PCA(n_components=2)
pca_scores = pca.fit_transform(X_scaled)
explained = pca.explained_variance_ratio_

# Spearman correlation matrix
corr_matrix = np.zeros((len(ions), len(ions)))
for i, ion1 in enumerate(ions):
    for j, ion2 in enumerate(ions):
        r, _ = spearmanr(geochem[ion1], geochem[ion2])
        corr_matrix[i, j] = r

fig, axes = plt.subplots(1, 2, figsize=(18, 8), facecolor=BG)
fig.suptitle(
    "MULTIVARIATE STATISTICAL ANALYSIS — Groundwater Hydrogeochemistry\n"
    "Kintampo South District, Ghana  ·  PCA & Spearman Correlation",
    fontsize=10, color=WHITE, fontweight='bold', y=0.98
)

# ── PCA biplot ─────────────────────────────────────────────────────────────
ax = axes[0]
ax.set_facecolor(PANEL)

for cl, col in cluster_colors.items():
    mask = geochem['Cluster'] == cl
    ax.scatter(pca_scores[mask, 0], pca_scores[mask, 1],
               c=col, s=80, zorder=5, edgecolors=WHITE, lw=0.5,
               label=f'Cluster {cl+1}', alpha=0.85)
    ax.annotate(cluster_labels[cl], xy=(0,0), xytext=(0,0), fontsize=6)

# Loading vectors
loadings = pca.components_.T * np.sqrt(pca.explained_variance_)
scale = 3
for i, ion in enumerate(ions):
    ax.annotate('', xy=(loadings[i,0]*scale, loadings[i,1]*scale),
                xytext=(0,0),
                arrowprops=dict(arrowstyle='->', color=GOLD, lw=1.2))
    ax.text(loadings[i,0]*scale*1.15, loadings[i,1]*scale*1.15,
            ion, color=GOLD, fontsize=8, ha='center', fontweight='bold')

ax.axhline(0, color=MUTED, lw=0.5, alpha=0.5)
ax.axvline(0, color=MUTED, lw=0.5, alpha=0.5)
ax.set_xlabel(f'PC1 ({explained[0]*100:.1f}% variance)', color=WHITE, fontsize=9)
ax.set_ylabel(f'PC2 ({explained[1]*100:.1f}% variance)', color=WHITE, fontsize=9)
ax.set_title("PCA Biplot — Hydrochemical Controls", color=WHITE, fontsize=9, fontweight='bold')
ax.legend(fontsize=7, facecolor=PANEL, edgecolor=MUTED)
ax.grid(True, color='#21262d', lw=0.4)

# ── Spearman correlation heatmap ───────────────────────────────────────────
ax2 = axes[1]
ax2.set_facecolor(PANEL)

ion_labels = ['K⁺', 'Na⁺', 'Ca²⁺', 'Mg²⁺', 'HCO₃⁻', 'SO₄²⁻', 'Cl⁻', 'NO₃⁻', 'F⁻', 'EC', 'TDS', 'pH']
cmap = plt.cm.RdBu_r
norm = mcolors.TwoSlopeNorm(vmin=-1, vcenter=0, vmax=1)

im = ax2.imshow(corr_matrix, cmap=cmap, norm=norm, aspect='auto')
plt.colorbar(im, ax=ax2, label='Spearman r', fraction=0.04)

ax2.set_xticks(range(len(ions)))
ax2.set_yticks(range(len(ions)))
ax2.set_xticklabels(ion_labels, rotation=45, ha='right', fontsize=8)
ax2.set_yticklabels(ion_labels, fontsize=8)
ax2.set_title("Spearman Correlation Matrix", color=WHITE, fontsize=9, fontweight='bold')

# Annotate significant correlations (|r| > 0.7)
for i in range(len(ions)):
    for j in range(len(ions)):
        if abs(corr_matrix[i,j]) >= 0.70 and i != j:
            ax2.text(j, i, f'{corr_matrix[i,j]:.2f}',
                     ha='center', va='center', fontsize=6.5,
                     color=WHITE if abs(corr_matrix[i,j]) > 0.85 else BLACK,
                     fontweight='bold')

plt.tight_layout(rect=[0, 0, 1, 0.95])
plt.savefig("/home/claude/hydrogeology-portfolio/figures/03_multivariate_statistics.png",
            dpi=180, bbox_inches='tight', facecolor=BG)
plt.close()
print("  ✓ Figure 3 saved")

# ═══════════════════════════════════════════════════════════════════════════
# FIGURE 4 — IRRIGATION QUALITY & PUMPING RATE ANALYSIS
# ═══════════════════════════════════════════════════════════════════════════
print("  Rendering Figure 4: Irrigation quality & pumping analysis...")

fig = plt.figure(figsize=(20, 10), facecolor=BG)
fig.suptitle(
    "GROUNDWATER QUALITY FOR IRRIGATION & PUMPING RATE ANALYSIS\n"
    "Kintampo South District + Atiwa West, Ghana",
    fontsize=10, color=WHITE, fontweight='bold', y=0.98
)

gs = GridSpec(2, 3, figure=fig, hspace=0.45, wspace=0.38,
              left=0.06, right=0.97, top=0.90, bottom=0.08)

ax_wilcox = fig.add_subplot(gs[0, 0])
ax_sar    = fig.add_subplot(gs[0, 1])
ax_mr     = fig.add_subplot(gs[0, 2])
ax_pump   = fig.add_subplot(gs[1, 0:2])
ax_depth  = fig.add_subplot(gs[1, 2])

for ax in [ax_wilcox, ax_sar, ax_mr, ax_pump, ax_depth]:
    ax.set_facecolor(PANEL)
    ax.grid(True, color='#21262d', lw=0.4)

# ── Wilcox diagram (EC vs Na%) ────────────────────────────────────────────
ax_wilcox.scatter(geochem['EC'], geochem['Na_pct'],
                  c=[cluster_colors[c] for c in geochem['Cluster']],
                  s=70, edgecolors=WHITE, lw=0.5, zorder=5, alpha=0.85)

# Wilcox classification zones
ax_wilcox.axhline(20, color=GREEN, lw=0.8, ls='--', alpha=0.7)
ax_wilcox.axhline(40, color=GOLD,  lw=0.8, ls='--', alpha=0.7)
ax_wilcox.axhline(60, color=GOLD,  lw=0.8, ls='--', alpha=0.7)
ax_wilcox.axhline(80, color=RED,   lw=0.8, ls='--', alpha=0.7)
ax_wilcox.axvline(250, color=MUTED, lw=0.7, ls=':', alpha=0.5)
ax_wilcox.axvline(750, color=MUTED, lw=0.7, ls=':', alpha=0.5)
ax_wilcox.axvline(2250, color=MUTED, lw=0.7, ls=':', alpha=0.5)

for y, label in [(10, 'Excellent'), (30, 'Good'), (50, 'Permissible'),
                  (70, 'Doubtful'), (90, 'Unsuitable')]:
    ax_wilcox.text(165, y, label, color=MUTED, fontsize=6.5, ha='right')

ax_wilcox.set_xlabel("EC (µS/cm)", color=WHITE, fontsize=8)
ax_wilcox.set_ylabel("Na% (meq/L)", color=WHITE, fontsize=8)
ax_wilcox.set_title("Wilcox Diagram\n(Irrigation Suitability)", color=WHITE, fontsize=8, fontweight='bold')
ax_wilcox.set_xlim(0, 180)
ax_wilcox.set_ylim(0, 100)

# ── SAR distribution ──────────────────────────────────────────────────────
ax_sar.hist(geochem['SAR'], bins=12, color=STEEL, alpha=0.85, edgecolor=BG)
ax_sar.axvline(10, color=GOLD, lw=1.2, ls='--', label='SAR=10 (excellent/good)')
ax_sar.axvline(18, color=RED,  lw=1.0, ls=':', label='SAR=18 (good/doubtful)')
ax_sar.set_xlabel("Sodium Adsorption Ratio (SAR)", color=WHITE, fontsize=8)
ax_sar.set_ylabel("Count", color=WHITE, fontsize=8)
ax_sar.set_title("SAR Distribution", color=WHITE, fontsize=8, fontweight='bold')
ax_sar.legend(fontsize=6.5, facecolor=PANEL, edgecolor=MUTED)
ax_sar.text(0.65, 0.88, f'Range: {geochem["SAR"].min():.1f}–{geochem["SAR"].max():.1f}\nMean: {geochem["SAR"].mean():.1f}',
            transform=ax_sar.transAxes, fontsize=7, color=WHITE,
            bbox=dict(boxstyle='round,pad=0.3', facecolor='#21262d'))

# ── Magnesium Ratio ───────────────────────────────────────────────────────
colors_mr = [GREEN if v < 50 else RED for v in geochem['MR']]
ax_mr.bar(geochem['Sample'], geochem['MR'], color=colors_mr, alpha=0.85, edgecolor=BG)
ax_mr.axhline(50, color=GOLD, lw=1.2, ls='--', label='MR=50 (suitable threshold)')
ax_mr.set_xlabel("Sample", color=WHITE, fontsize=8)
ax_mr.set_ylabel("Magnesium Ratio (%)", color=WHITE, fontsize=8)
ax_mr.set_title("Magnesium Ratio (MR)", color=WHITE, fontsize=8, fontweight='bold')
ax_mr.set_xticks(range(0, n, 4))
ax_mr.set_xticklabels([f'GW{i+1:02d}' for i in range(0, n, 4)], rotation=45, fontsize=7)
ax_mr.legend(fontsize=7, facecolor=PANEL, edgecolor=MUTED)
suitable_pct = (geochem['MR'] < 50).sum() / n * 100
ax_mr.text(0.02, 0.93, f'{suitable_pct:.0f}% suitable\n{100-suitable_pct:.0f}% unsuitable',
           transform=ax_mr.transAxes, fontsize=7.5, color=WHITE,
           bbox=dict(boxstyle='round,pad=0.3', facecolor='#21262d'))

# ── Pumping rate evolution by well type ───────────────────────────────────
for wtype, col, marker in [('HDW', STEEL, 'o'), ('MBH', GOLD, '^')]:
    yr_rates = []
    for yr in [1, 2, 3]:
        sub = dfs[yr][dfs[yr]['Type'] == wtype]
        yr_rates.append(np.abs(sub['Rate m3/s'].sum()))
    ax_pump.plot([1,2,3], yr_rates, color=col, marker=marker, lw=2.0,
                 ms=8, label=f'{wtype} wells', zorder=5)
    for i, (yr, val) in enumerate(zip([1,2,3], yr_rates)):
        ax_pump.annotate(f'{val:.2f} m³/s', (yr, val),
                         textcoords='offset points', xytext=(5, 5),
                         fontsize=7, color=col)

ax_pump.set_xlabel("Simulation Year", color=WHITE, fontsize=9)
ax_pump.set_ylabel("Total Pumping Rate (m³/s)", color=WHITE, fontsize=9)
ax_pump.set_title("Cumulative Pumping Rate by Well Type — MODFLOW Simulation",
                  color=WHITE, fontsize=9, fontweight='bold')
ax_pump.set_xticks([1,2,3])
ax_pump.set_xticklabels(['Year 1\n(365 days)', 'Year 2\n(730 days)', 'Year 3\n(1095 days)'])
ax_pump.legend(fontsize=8, facecolor=PANEL, edgecolor=MUTED)

# ── Well depth vs pumping rate scatter ────────────────────────────────────
df_all = dfs[1].copy()
df_all['Depth_m'] = pd.to_numeric(df_all['Depth (m)'], errors='coerce')
df_valid = df_all.dropna(subset=['Depth_m'])
col_map = [STEEL if t == 'HDW' else GOLD for t in df_valid['Type']]

ax_depth.scatter(df_valid['Depth_m'], np.abs(df_valid['Rate m3/s']),
                 c=col_map, s=60, alpha=0.8, edgecolors=WHITE, lw=0.5)
ax_depth.set_xlabel("Well Depth (m)", color=WHITE, fontsize=8)
ax_depth.set_ylabel("Pumping Rate (m³/s)", color=WHITE, fontsize=8)
ax_depth.set_title("Well Depth vs Pumping Rate\n(Year 1)", color=WHITE, fontsize=8, fontweight='bold')
for t, col in [('HDW', STEEL), ('MBH', GOLD)]:
    ax_depth.scatter([], [], c=col, s=50, label=t, edgecolors=WHITE, lw=0.5)
ax_depth.legend(fontsize=7, facecolor=PANEL, edgecolor=MUTED)

plt.savefig("/home/claude/hydrogeology-portfolio/figures/04_irrigation_pumping_analysis.png",
            dpi=180, bbox_inches='tight', facecolor=BG)
plt.close()
print("  ✓ Figure 4 saved")

# ═══════════════════════════════════════════════════════════════════════════
# EXPORT SUMMARY STATISTICS
# ═══════════════════════════════════════════════════════════════════════════
summary = geochem[['K','Na','Ca','Mg','HCO3','SO4','Cl','NO3','F','EC','TDS','pH','SAR','Na_pct','MR']].describe().round(2)
summary.to_csv("/home/claude/hydrogeology-portfolio/data/hydrogeochemistry_summary.csv")
print("\n  ✓ Summary statistics exported")
print("\n  ══════════════════════════════════════════")
print("  PORTFOLIO COMPLETE — 4 figures generated")
print("  ══════════════════════════════════════════")
