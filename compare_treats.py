import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
from scipy.stats import theilslopes

from nernst import (HERE, TANKS, WINDOW, WINDOW_DAYS, DROP_LAST, LABELS, COLORS, REF_E25_MV,
                    load, bin_mean, phase_bounds, phase_slopes, draw_fe_pourbaix, plot_nernst)

PH_THRESHOLDS = [5.5, 4.5, 3.5]
PLOT_VARS = ['pH', 'ORP', 'SpCond', 'DO', 'Temp', 'Turbidity']


def logistic(t, p0, pf, t50, w):
    return pf + (p0 - pf) / (1 + np.exp((t - t50) / w))


tanks = {name: load(name) for name in TANKS}
print(f"\nWindow: {WINDOW_DAYS} days per tank ({', '.join(f'{k}={v}' for k, v in WINDOW.items())}) after dropping "
      f"the last {DROP_LAST} readings; time = days since window start\n")

# 1. Summary metrics per tank
rows = []
fits = {}
for name, df in tanks.items():
    h = bin_mean(df)
    tt = h.index.to_numpy(dtype=float)
    first, last = df[df.index <= 0.25], df[df.index >= df.index.max() - 0.25]
    sen = theilslopes(h['pH'], tt)[0]
    try:
        p, _ = curve_fit(logistic, tt, h['pH'], p0=[h['pH'].iloc[0], h['pH'].iloc[-1], tt.mean(), 2],
                         maxfev=20000)
        fits[name] = p
        r2 = 1 - np.var(h['pH'] - logistic(tt, *p)) / np.var(h['pH'])
    except RuntimeError:
        p, r2 = [np.nan] * 4, np.nan
    roll = df['pH'].rolling(24, center=True, min_periods=12).mean()
    row = {'Tank': name, 'Days': round(df.index.max(), 2), 'n': len(df),
           'pH start': round(first['pH'].mean(), 2), 'pH end': round(last['pH'].mean(), 2),
           'Sen slope pH/day': round(sen, 3),
           'Logistic t50 (day)': round(p[2], 1), 'Logistic width w (d)': round(p[3], 2),
           'Max rate pH/day': round(-(p[0] - p[1]) / (4 * p[3]), 2), 'Logistic R2': round(r2, 3)}
    for th in PH_THRESHOLDS:
        below = roll[roll < th]
        row[f'Day pH<{th}'] = round(below.index[0], 1) if len(below) else None
    row.update({'ORP min (mV)': round(df['ORP'].min(), 0), 'Day ORP min': round(df['ORP'].idxmin(), 1),
                'ORP end (mV)': round(last['ORP'].mean(), 0),
                'DO min (mg/L)': round(df['DO'].min(), 2), 'Day DO min': round(df['DO'].idxmin(), 1),
                'SpCond change (\u00b5S/cm)': round(last['SpCond'].mean() - first['SpCond'].mean(), 0),
                'Temp mean (\u00b0C)': round(df['Temp'].mean(), 2)})
    rows.append(row)
print("== Tank comparison ==")
print(pd.DataFrame(rows).set_index('Tank').T.to_string())

# 2. Nernst slopes per phase (phases from nersnt.PHASES, automatic where not set), compared with theory
k_mv = 0.1984 * (273.15 + pd.concat(tanks.values())['Temp'].mean())
print(f"\n== Nernst slopes per phase (theory: 0, {-k_mv:.0f}, {-3 * k_mv:.0f} mV/pH) ==")
bounds = {name: phase_bounds(name, df) for name, df in tanks.items()}
tables = {name: phase_slopes(df, bounds[name], k_mv) for name, df in tanks.items()}
cols = ['Tank', 'Phase', 'Days', 'pH', 'ORP (mV)', 'DO mean', 'Slope mV/pH', 'R2', 'H+/e- (m/n)', 'Closest couple']
print(pd.concat([t.assign(Tank=n) for n, t in tables.items()])[cols].to_string(index=False))

# 3. Stacked time series
plot_vars = [v for v in PLOT_VARS if any(v in df for df in tanks.values())]
fig, axes = plt.subplots(len(plot_vars), 1, sharex=True, figsize=(10, 2 * len(plot_vars)))
for a, v in zip(axes, plot_vars):
    for name, df in tanks.items():
        if v in df:
            a.plot(df.index, df[v], color=COLORS[name], linewidth=0.8, label=name)
            if v == 'pH' and name in fits:
                a.plot(df.index, logistic(df.index, *fits[name]), color=COLORS[name], linestyle='--', linewidth=1)
    a.set_ylabel(LABELS[v])
    a.grid(alpha=0.4)
axes[0].legend(ncol=3, loc='upper right')
axes[0].set_title(f'{WINDOW_DAYS}-day window per tank ({", ".join(f"{k}: {v}" for k, v in WINDOW.items())}); '
                  'dashed: logistic pH fit')
axes[-1].set_xlabel('Days since start of window')
fig.savefig(HERE / 'compare_timeseries.png', dpi=110, bbox_inches='tight')

# 4. ORP vs pH with per-phase Nernst fits, all tanks on the same pH and ORP scale
all_data = pd.concat(tanks.values())
pad_orp = 0.05 * (all_data['ORP'].max() - all_data['ORP'].min())
xlim = (all_data['pH'].min() - 0.1, all_data['pH'].max() + 0.1)
ylim = (all_data['ORP'].min() - pad_orp, all_data['ORP'].max() + pad_orp)
fig2, axes2 = plt.subplots(1, len(tanks), figsize=(6.5 * len(tanks), 6), sharex=True, sharey=True)
for a, (name, df) in zip(axes2, tanks.items()):
    slope, intercept = np.polyfit(df['pH'], df['ORP'], 1)
    plot_nernst(a, name, df, tables[name], {'bounds': bounds[name], 'slope': slope, 'intercept': intercept},
                xlim, ylim)
for a in axes2[1:]:
    a.set_ylabel('')
fig2.suptitle(f'Nernst slopes per phase (theory: 0, {-k_mv:.0f}, {-3 * k_mv:.0f} mV/pH)')
fig2.tight_layout()
fig2.savefig(HERE / 'compare_nernst_phases.png', dpi=110, bbox_inches='tight')

# 5. Eh-pH diagram (Fe-O-H, 25 C) with all tank paths
fig3, ax3 = plt.subplots(figsize=(9, 7))
logfe = draw_fe_pourbaix(ax3)
for name, df in tanks.items():
    sm = bin_mean(df[['pH', 'Eh']])
    sx, sy = sm['pH'].to_numpy(), sm['Eh'].to_numpy() / 1000
    ax3.scatter(df['pH'], df['Eh'] / 1000, s=3, alpha=0.15, color=COLORS[name])
    ax3.plot(sx, sy, color=COLORS[name], linewidth=2, label=name)
    for j in range(0, len(sx) - 1, 4):
        ax3.annotate('', xy=(sx[j + 1], sy[j + 1]), xytext=(sx[j], sy[j]),
                     arrowprops=dict(arrowstyle='->', color=COLORS[name], lw=1.5))
    ax3.plot(sx[0], sy[0], 'o', color=COLORS[name], markersize=9, mec='k')
    ax3.plot(sx[-1], sy[-1], 's', color=COLORS[name], markersize=9, mec='k')
ax3.set_title(f'Eh-pH paths, Fe-O-H system (a$_{{Fe}}$=10$^{{{logfe:.0f}}}$, 25 \u00b0C); circle=start, square=end\n'
              f'Eh = ORP + {REF_E25_MV:.0f} mV (Ag/AgCl reference assumed)')
ax3.legend(loc='upper right')
fig3.savefig(HERE / 'compare_eh_ph.png', dpi=150, bbox_inches='tight')
plt.show()
