import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

HERE = Path(__file__).parent
TANKS = {'T1': 'data_T1.xlsx', 'T4': 'data_T4.xlsx', 'T5': 'data_T5.xlsx'}
# Which window to keep per tank: 'first' = from deployment, 'last' = ending at the last kept reading
WINDOW = {'T1': 'first', 'T4': 'last', 'T5': 'last'}
WINDOW_DAYS = 21
DROP_LAST = 8           # readings discarded at the end of each file
MIN_SPCOND = 50         # uS/cm; readings below this are treated as sonde out of water (maintenance) and removed
RESAMPLE_HOURS = 6      # averaging window for multivariable regressions and segmentation (reduces autocorrelation)

# Phase starts in days since window start; None = detect N_PHASES automatically from the pH/ORP trajectory.
# T4: the first ~5 h are excluded as sensor warm-up (pH climbs 6.1 -> 7.4 while probes equilibrate).
PHASES = {
    'T1': None,
    'T4': {'A: buffered O2 consumption': 0.2,
           'B: reducing event / Fe(OH)3 precipitation': 3.45,
           'C: buffer collapse': 8.45,
           'D: Fe3+-poised acidic plateau': 12.95},
    'T5': None,
}
N_PHASES = 4
MIN_PHASE_POINTS = 6    # minimum automatic phase length in RESAMPLE_HOURS steps (6 x 6 h = 1.5 days)

# ORP -> Eh (SHE) conversion. YSI EXO ORP probes use an Ag/AgCl reference; adjust if yours differs
# (e.g. Ag/AgCl saturated KCl: 199 mV, -1.0 mV/C).
REF_E25_MV = 205.0      # Ag/AgCl, 3.5 M KCl, at 25 C
REF_DT_MV_PER_C = -0.73

# Eh-pH (Pourbaix) diagram settings for the Fe-O-H system at 25 C
FE_ACTIVITY = 1e-4      # dissolved Fe activity used for the stability-field boundaries (~5.6 mg/L)
LOGK_FEOH3 = 4.891      # Fe(OH)3(a) + 3H+ = Fe3+ + 3H2O (phreeqc.dat)
LOGK_FEOH2 = 13.564     # Fe(OH)2 + 2H+ = Fe2+ + 2H2O (phreeqc.dat)

RENAME = {'ORP MV': 'ORP', 'PH': 'pH', 'ODO MG/L': 'DO'}
VARS = ['ORP', 'pH', 'Temp', 'SpCond', 'DO', 'Turbidity']
LABELS = {'pH': 'pH', 'ORP': 'ORP (mV)', 'SpCond': 'SpCond (\u00b5S/cm)', 'DO': 'DO (mg/L)',
          'Temp': 'Temp (\u00b0C)', 'Turbidity': 'Turbidity (FNU)'}
COLORS = {'T1': 'tab:blue', 'T4': 'tab:orange', 'T5': 'tab:green'}
THEORY = {'Fe3+/Fe2+ (m/n=0)': 0, '1 H+ per e-, e.g. O2/H2O (m/n=1)': 1, 'Fe(OH)3/Fe2+ (m/n=3)': 3}


def load(name):
    path = HERE / TANKS[name]
    raw = pd.read_excel(path)
    t = pd.to_datetime(raw['DATE (M/d/yyyy)'].astype(str).str[:10] + ' ' + raw['TIME (h:mm:ss tt)'].astype(str))
    raw = raw.drop(columns=['DATE (M/d/yyyy)', 'TIME (h:mm:ss tt)'])
    raw.columns = [RENAME.get(c, 'SpCond' if c.startswith('SPCOND') else 'Temp' if c.startswith('TEMP')
                              else 'Turbidity' if c.startswith('TURB') else c) for c in raw.columns]
    raw.index = t
    df = raw.sort_index().dropna(subset=['pH', 'ORP']).iloc[:-DROP_LAST]
    out_of_water = df['SpCond'] < MIN_SPCOND
    if out_of_water.any():
        print(f"{path.name}: removed {out_of_water.sum()} out-of-water readings (SpCond < {MIN_SPCOND})")
    df = df[~out_of_water]
    if WINDOW[name] == 'first':
        df = df[df.index <= df.index.min() + pd.Timedelta(days=WINDOW_DAYS)]
    else:
        df = df[df.index >= df.index.max() - pd.Timedelta(days=WINDOW_DAYS)]
    print(f"{path.name}: {WINDOW[name]} {WINDOW_DAYS} days -> {df.index.min()} to {df.index.max()} "
          f"({len(df)} readings)")
    # Calendar time is discarded: index becomes elapsed days since the start of the window
    df.index = (df.index - df.index.min()).total_seconds() / 86400
    df.index.name = 'day'
    df['Eh'] = df['ORP'] + REF_E25_MV + REF_DT_MV_PER_C * (df['Temp'] - 25)
    return df[[c for c in VARS if c in df.columns] + ['Eh']]


def bin_mean(df, hours=RESAMPLE_HOURS):
    return df.groupby(np.floor(df.index * 24 / hours) * hours / 24).mean()


def fit(y, X):
    A = np.column_stack([np.ones(len(X)), X])
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    resid = y - A @ coef
    return coef, 1 - resid.var() / y.var()


def segment(X, k, min_len):
    """Optimal split of rows of X into k contiguous segments, each fitted by a straight line in time."""
    n = len(X)
    t = np.arange(n)
    cost = np.full((n + 1, n + 1), np.inf)
    for i in range(n):
        for j in range(i + min_len, n + 1):
            A = np.column_stack([np.ones(j - i), t[i:j]])
            _, res, *_ = np.linalg.lstsq(A, X[i:j], rcond=None)
            cost[i, j] = res.sum() if res.size else 0.0
    best = np.full((k + 1, n + 1), np.inf)
    prev = np.zeros((k + 1, n + 1), dtype=int)
    best[0, 0] = 0
    for s in range(1, k + 1):
        for j in range(n + 1):
            c = best[s - 1, :j] + cost[:j, j]
            if c.size:
                prev[s, j] = np.argmin(c)
                best[s, j] = c[prev[s, j]]
    cuts, j = [], n
    for s in range(k, 0, -1):
        cuts.append(j)
        j = prev[s, j]
    return sorted([0] + cuts)


def phase_bounds(name, df):
    """Return {phase label: (start day, end day)} using manual PHASES or automatic segmentation."""
    if PHASES.get(name):
        labels, starts = list(PHASES[name]), list(PHASES[name].values())
    else:
        h = bin_mean(df[['pH', 'ORP']])
        cuts = segment(((h - h.mean()) / h.std()).values, N_PHASES, MIN_PHASE_POINTS)[:-1]
        starts = [df.index.min()] + [h.index[c] for c in cuts[1:]]
        labels = [f'P{i + 1}' for i in range(len(starts))]
    ends = starts[1:] + [df.index.max() + 1e-9]
    return dict(zip(labels, zip(starts, ends)))


def phase_slopes(df, bounds, k_mv):
    rows = []
    for label, (a, b) in bounds.items():
        s = df[(df.index >= a) & (df.index < b)]
        if len(s) < 10:
            continue
        m, c = np.polyfit(s['pH'], s['ORP'], 1)
        ratio = -m / k_mv
        closest = min(THEORY, key=lambda x: abs(THEORY[x] - ratio)) if ratio > -0.3 else 'none (ORP rises with pH)'
        rows.append({'Phase': label, 'Days': f"{a:.1f}-{min(b, df.index.max()):.1f}", 'n': len(s),
                     'pH': f"{s['pH'].iloc[0]:.2f}->{s['pH'].iloc[-1]:.2f}",
                     'ORP (mV)': f"{s['ORP'].iloc[0]:.0f}->{s['ORP'].iloc[-1]:.0f}",
                     'DO mean': round(s['DO'].mean(), 2), 'Slope mV/pH': round(m, 1), 'Intercept': round(c, 0),
                     'R2': round(np.corrcoef(s['pH'], s['ORP'])[0, 1] ** 2, 2),
                     'H+/e- (m/n)': round(ratio, 2), 'Closest couple': closest})
    return pd.DataFrame(rows)


def draw_fe_pourbaix(ax, pmin=1, pmax=10, emin=-0.4, emax=1.2):
    k = 0.05916
    logfe = np.log10(FE_ACTIVITY)
    e0_feoh3_fe2 = 0.771 + k * LOGK_FEOH3               # Fe(OH)3 + 3H+ + e- = Fe2+ + 3H2O
    ph_triple = (LOGK_FEOH3 - logfe) / 3                # Fe3+ / Fe2+ / Fe(OH)3 triple point
    ph_fe2_feoh2 = (LOGK_FEOH2 - logfe) / 2             # Fe2+ / Fe(OH)2 boundary
    e_corner = e0_feoh3_fe2 - k * logfe - 3 * k * ph_fe2_feoh2
    p = np.array([pmin, pmax])
    ax.plot(p, 1.229 - k * p, 'b--', linewidth=1)
    ax.plot(p, -k * p, 'b--', linewidth=1)
    ax.text(pmax - 0.1, 1.229 - k * pmax + 0.02, 'O$_2$/H$_2$O', color='b', ha='right', fontsize=9)
    ax.text(pmin + 0.1, -k * (pmin + 0.1) + 0.02, 'H$_2$O/H$_2$', color='b', fontsize=9)
    ax.plot([pmin, ph_triple], [0.771, 0.771], 'k-')
    ax.plot([ph_triple, ph_triple], [0.771, emax], 'k-')
    p2 = np.array([ph_triple, ph_fe2_feoh2])
    ax.plot(p2, e0_feoh3_fe2 - k * logfe - 3 * k * p2, 'k-')
    ax.plot([ph_fe2_feoh2, ph_fe2_feoh2], [emin, e_corner], 'k-')
    ax.plot([ph_fe2_feoh2, pmax], [e_corner, e_corner - k * (pmax - ph_fe2_feoh2)], 'k-')
    ax.text(1.6, 0.95, 'Fe$^{3+}$', fontsize=13)
    ax.text(2.0, 0.1, 'Fe$^{2+}$', fontsize=13)
    ax.text(8.0, 0.3, 'Fe(OH)$_3$', fontsize=13)
    ax.text(9.0, -0.35, 'Fe(OH)$_2$', fontsize=11)
    ax.set(xlim=(pmin, pmax), ylim=(emin, emax), xlabel='pH', ylabel='Eh (V vs SHE)')
    ax.grid(alpha=0.3)
    return logfe


def analyze(name, df):
    """Full single-tank analysis; prints results, saves plots and returns a summary and the phase table."""
    print(f"\n{'=' * 30} {name} ({df.index.max():.1f} days, n={len(df)}) {'=' * 30}")
    num = df[[c for c in VARS if c in df.columns]]
    days = df.index.to_numpy(dtype=float)
    summary = {}

    # Nernst regression over the whole window: ORP = slope * pH + E0'
    slope, intercept = np.polyfit(df['pH'], df['ORP'], 1)
    r_squared = np.corrcoef(df['pH'], df['ORP'])[0, 1] ** 2
    k_mv = 0.1984 * (273.15 + df['Temp'].mean())
    print("\n== Nernst regression (all data) ==")
    print(f"Apparent Standard Potential (Intercept): {intercept:.2f} mV")
    print(f"Empirical Nernst Slope: {slope:.2f} mV/pH (ideal at {df['Temp'].mean():.1f} C: {-k_mv:.1f})")
    print(f"Goodness of Fit (R-squared): {r_squared:.4f}")
    summary.update({'Nernst slope, all data (mV/pH)': round(slope, 1), "E0' intercept (mV)": round(intercept, 0),
                    'Nernst R2, all data': round(r_squared, 3)})

    # Nernst slopes per phase, compared with theory.
    # For a couple Ox + m H+ + n e- = Red, dE/dpH = -(m/n) * k with k = 2.303RT/F.
    bounds = phase_bounds(name, df)
    phases = phase_slopes(df, bounds, k_mv)
    print(f"\n== Nernst slopes per phase (theory: 0, {-k_mv:.0f}, {-3 * k_mv:.0f} mV/pH) ==")
    print(phases.to_string(index=False))
    print("Note: a positive slope means ORP is not controlled by a single pH-dependent couple in that phase.")

    # Trends over time (per day)
    print("\n== Linear trends over time ==")
    for col in num.columns:
        m, _ = np.polyfit(days, num[col], 1)
        r2 = np.corrcoef(days, num[col])[0, 1] ** 2
        print(f"{col:>10}: {m:+.4f} per day (R2={r2:.2f})")
        summary[f'Trend {col} per day'] = round(m, 3)

    print("\n== Daily means (day since start) ==")
    print(num.groupby(np.floor(days).astype(int)).mean().round(2).to_string())

    # Correlations and multivariable regressions
    print("\n== Pearson correlations ==")
    corr = num.corr()
    print(corr.round(2).to_string())
    for v in ['SpCond', 'DO', 'Turbidity']:
        if v in corr:
            summary[f'r(pH, {v})'] = round(corr.loc['pH', v], 2)

    h = bin_mean(num).dropna()
    z = (h - h.mean()) / h.std()
    dz = h.diff().dropna()
    dz = (dz - dz.mean()) / dz.std()
    predictors = [c for c in ['Temp', 'SpCond', 'DO', 'Turbidity'] if c in num.columns]
    print(f"\n== Multivariable regressions on {RESAMPLE_HOURS}h means (standardized betas) ==")
    for target, X_cols in [('pH', predictors), ('ORP', predictors), ('ORP', ['pH'] + predictors)]:
        coef, r2 = fit(z[target].values, z[X_cols].values)
        _, r2_diff = fit(dz[target].values, dz[X_cols].values)
        betas = ', '.join(f"{c}={b:+.2f}" for c, b in zip(X_cols, coef[1:]))
        model = f"{target} ~ {' + '.join(X_cols)}"
        print(f"{model}: R2={r2:.3f} (on {RESAMPLE_HOURS}h changes: {r2_diff:.3f}) | {betas}")
        key = f"{target} ~ {'pH + sonde' if 'pH' in X_cols else 'sonde'}"
        summary[f'R2 {key}'] = round(r2, 3)
        summary[f'R2 {key} ({RESAMPLE_HOURS}h changes)'] = round(r2_diff, 3)

    # Plots (the ORP vs pH figures are drawn in main() so all tanks share the same axes)
    colors = plt.cm.tab10.colors
    fig3, ax3 = plt.subplots(figsize=(9, 7))
    logfe = draw_fe_pourbaix(ax3)
    ax3.scatter(df['pH'], df['Eh'] / 1000, c=days, cmap='viridis', s=6, alpha=0.4)
    fig3.colorbar(ax3.collections[-1], label='Days since start')
    smooth = bin_mean(df[['pH', 'Eh']])
    sx, sy = smooth['pH'].to_numpy(), smooth['Eh'].to_numpy() / 1000
    ax3.plot(sx, sy, color='red', linewidth=1.5)
    for j in range(0, len(sx) - 1, 4):
        ax3.annotate('', xy=(sx[j + 1], sy[j + 1]), xytext=(sx[j], sy[j]),
                     arrowprops=dict(arrowstyle='->', color='red', lw=1.5))
    for i, (label, (a, b)) in enumerate(bounds.items()):
        s = df[(df.index >= a) & (df.index < b)]
        if len(s):
            ax3.annotate(label.split(':')[0], (s['pH'].median(), s['Eh'].median() / 1000), fontsize=12,
                         weight='bold', xytext=(8, -18), textcoords='offset points', color=colors[i])
    ax3.plot(sx[0], sy[0], 'go', markersize=9, label='Start')
    ax3.plot(sx[-1], sy[-1], 'rs', markersize=9, label='End')
    ax3.set_title(f'{name}: Eh-pH path, Fe-O-H system (a$_{{Fe}}$=10$^{{{logfe:.0f}}}$, 25 \u00b0C)\n'
                  f'Eh = ORP + {REF_E25_MV:.0f} mV (Ag/AgCl reference assumed)')
    ax3.legend(loc='upper right')
    fig3.savefig(HERE / f'eh_ph_diagram_{name}.png', dpi=150, bbox_inches='tight')
    plt.close('all')
    return summary, phases, {'bounds': bounds, 'slope': slope, 'intercept': intercept, 'k_mv': k_mv}


def plot_nernst(ax, name, df, phases, nernst, xlim, ylim):
    """ORP vs pH with per-phase Nernst fits and the (non-physical) all-data fit."""
    colors = plt.cm.tab10.colors
    for i, (label, (a, b)) in enumerate(nernst['bounds'].items()):
        s = df[(df.index >= a) & (df.index < b)]
        row = phases[phases['Phase'] == label]
        if row.empty:
            continue
        m, c = row['Slope mV/pH'].iloc[0], row['Intercept'].iloc[0]
        ax.scatter(s['pH'], s['ORP'], s=8, alpha=0.35, color=colors[i])
        xs = np.array([s['pH'].min(), s['pH'].max()])
        ax.plot(xs, m * xs + c, color=colors[i], linewidth=2.5, label=f"{label} (d{a:.1f}+): {m:+.1f} mV/pH")
    slope, intercept = nernst['slope'], nernst['intercept']
    xs = np.sort(df['pH'].values)
    ax.plot(xs, slope * xs + intercept, 'k--', linewidth=1, label=f'All data: {slope:+.1f} mV/pH (not physical)')
    ax.set(title=name, xlabel='pH', ylabel='ORP (mV)', xlim=xlim, ylim=ylim)
    ax.legend(fontsize=8)
    ax.grid(True, linestyle='--', alpha=0.6)


# Variables used to colour the ORP vs pH points: (column, colourbar label, colormap)
COLOR_BY = [('Day', 'Days since start', 'viridis'), ('DO', LABELS['DO'], 'RdYlBu'),
            ('SpCond', LABELS['SpCond'], 'plasma')]


def plot_nernst_by_variable(tanks, phase_tables, nernst, xlim, ylim, title):
    """Grid of ORP vs pH (rows = sonde variable used as colour, columns = tanks) on common scales."""
    rows = [r for r in COLOR_BY if r[0] == 'Day' or any(r[0] in df for df in tanks.values())]
    fig, axes = plt.subplots(len(rows), len(tanks), figsize=(5.5 * len(tanks), 4.2 * len(rows)),
                             sharex=True, sharey=True, squeeze=False, layout='constrained')
    for r, (var, cbar_label, cmap) in enumerate(rows):
        values = pd.concat([df.index.to_series() if var == 'Day' else df[var]
                            for df in tanks.values() if var == 'Day' or var in df])
        vmin, vmax = np.nanpercentile(values, [1, 99])  # robust shared colour range (ignores spikes)
        sc = None
        for c, (name, df) in enumerate(tanks.items()):
            ax = axes[r, c]
            ax.set(xlim=xlim, ylim=ylim)
            ax.grid(True, linestyle='--', alpha=0.5)
            if r == 0:
                ax.set_title(name, fontsize=13)
            if c == 0:
                ax.set_ylabel('ORP (mV)')
            if r == len(rows) - 1:
                ax.set_xlabel('pH')
            if var != 'Day' and var not in df:
                ax.text(0.5, 0.5, f'{var} not measured', transform=ax.transAxes, ha='center', color='gray')
                continue
            colour = df.index.to_numpy() if var == 'Day' else df[var]
            sc = ax.scatter(df['pH'], df['ORP'], c=colour, cmap=cmap, vmin=vmin, vmax=vmax, s=6, alpha=0.7)
            phases = phase_tables[name]
            for label, (a, b) in nernst[name]['bounds'].items():
                row = phases[phases['Phase'] == label]
                if row.empty:
                    continue
                s = df[(df.index >= a) & (df.index < b)]
                m, k = row['Slope mV/pH'].iloc[0], row['Intercept'].iloc[0]
                xs = np.array([s['pH'].min(), s['pH'].max()])
                ax.plot(xs, m * xs + k, color='k', linewidth=1.5)
                ax.annotate(f"{label.split(':')[0]} {m:+.0f}", (xs.mean(), m * xs.mean() + k), fontsize=8,
                            xytext=(4, 6), textcoords='offset points',
                            bbox=dict(boxstyle='round,pad=0.15', fc='white', ec='none', alpha=0.7))
        if sc is not None:
            fig.colorbar(sc, ax=axes[r, :], label=cbar_label, shrink=0.9)
    fig.suptitle(title, fontsize=13)
    return fig


def main():
    tanks = {name: load(name) for name in TANKS}
    print(f"\nWindow: {WINDOW_DAYS} days per tank ({', '.join(f'{k}={v}' for k, v in WINDOW.items())}) after "
          f"dropping the last {DROP_LAST} readings; time = days since window start")
    summaries, phase_tables, nernst = {}, {}, {}
    for name, df in tanks.items():
        summaries[name], phase_tables[name], nernst[name] = analyze(name, df)

    # ORP vs pH plots on a common scale: one file per tank plus all tanks in a single figure
    all_data = pd.concat(tanks.values())
    pad_ph, pad_orp = 0.1, 0.05 * (all_data['ORP'].max() - all_data['ORP'].min())
    xlim = (all_data['pH'].min() - pad_ph, all_data['pH'].max() + pad_ph)
    ylim = (all_data['ORP'].min() - pad_orp, all_data['ORP'].max() + pad_orp)
    k_mv = 0.1984 * (273.15 + all_data['Temp'].mean())
    theory = f'theory: 0, {-k_mv:.0f}, {-3 * k_mv:.0f} mV/pH'
    for name, df in tanks.items():
        fig, ax = plt.subplots(figsize=(8, 5.5))
        plot_nernst(ax, name, df, phase_tables[name], nernst[name], xlim, ylim)
        ax.set_title(f'{name}: ORP vs pH per phase ({theory})')
        fig.savefig(HERE / f'nernst_regression_{name}.png', dpi=150, bbox_inches='tight')
    fig, axes = plt.subplots(1, len(tanks), figsize=(6.5 * len(tanks), 6), sharex=True, sharey=True)
    for ax, (name, df) in zip(np.atleast_1d(axes), tanks.items()):
        plot_nernst(ax, name, df, phase_tables[name], nernst[name], xlim, ylim)
    for ax in np.atleast_1d(axes)[1:]:
        ax.set_ylabel('')
    fig.suptitle(f'ORP vs pH per phase, all tanks on the same scale ({theory})')
    fig.tight_layout()
    fig.savefig(HERE / 'nernst_regression_all.png', dpi=150, bbox_inches='tight')
    fig = plot_nernst_by_variable(tanks, phase_tables, nernst, xlim, ylim,
                                  f'ORP vs pH coloured by sonde variables; black lines: phase fits in mV/pH ({theory})')
    fig.savefig(HERE / 'nernst_by_variable.png', dpi=120, bbox_inches='tight')
    plt.close('all')

    print(f"\n{'=' * 30} Comparison across tanks {'=' * 30}")
    print(pd.DataFrame(summaries).to_string())
    print("\n== Nernst slopes per phase, all tanks ==")
    cols = ['Tank', 'Phase', 'Days', 'pH', 'ORP (mV)', 'DO mean', 'Slope mV/pH', 'R2', 'H+/e- (m/n)', 'Closest couple']
    print(pd.concat([t.assign(Tank=n) for n, t in phase_tables.items()])[cols].to_string(index=False))


if __name__ == '__main__':
    main()
