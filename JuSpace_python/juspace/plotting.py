import numpy as np
from scipy import stats
from pathlib import Path


def colors(n):
    h = np.linspace(25, 385, n+1)*np.pi/180
    fy = (65+16)/116
    fx, fz = fy+np.cos(h)*75/500, fy-np.sin(h)*75/200
    x = np.where(fx**3 <= .008856, (116*fx-16)/903.3, fx**3)
    z = np.where(fz <= .008856, (116*fz-16)/903.3, fz**3)
    xyz = np.column_stack([x, np.full(n+1, fy**3), z])*[.9505, 1, 1.089]
    transform = np.array([[3.2406, -1.5372, -.4986], [-.9689, 1.8758, .0415], [.0557, -.2040, 1.057]])
    rgb = xyz @ transform.T
    high = rgb > .0031308
    rgb[high] = 1.055*rgb[high]**(1/2.4)-.055
    rgb[~high] *= 12.92
    return np.clip(rgb[:-1], 0, 1)


def matlab_box_stats(column):
    values = np.asarray(column)
    values = values[np.isfinite(values)]
    if not values.size:
        return dict(q1=np.nan, med=np.nan, q3=np.nan, whislo=np.nan, whishi=np.nan, fliers=[])
    # MATLAB prctile places sorted observations at (i-.5)/n (Hazen).
    q1, median, q3 = np.percentile(values, [25, 50, 75], method='hazen')
    iqr = q3-q1
    inside = values[(values >= q1-1.5*iqr) & (values <= q3+1.5*iqr)]
    return dict(q1=q1, med=median, q3=q3, whislo=inside.min(), whishi=inside.max(), fliers=[])


def scatter_fit(x, y):
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    fitted = stats.linregress(x, y)
    grid = x.min()+.1*np.arange(int(np.floor((x.max()-x.min())/.1+1e-12))+1)
    line = fitted.intercept+fitted.slope*grid
    residual = y-(fitted.intercept+fitted.slope*x)
    se = np.sqrt(np.sum(residual**2)/(len(x)-2)*(1/len(x)+(grid-x.mean())**2/np.sum((x-x.mean())**2)))
    # The positional .95 in legacy glmval is CONFLEV, not the Alpha option.
    delta = stats.t.ppf(.975, len(x)-2)*se
    return grid, line, delta


def bar_plot(figure, result, fdr=False):
    figure.clear()
    ax = figure.add_subplot(111)
    values = np.asarray(result['stats']['res_ind'])
    display = np.where(np.isfinite(values), values, np.nan)
    m = values.shape[1]
    palette = colors(m)
    positions = np.arange(1, m+1)
    if len(values) == 1:
        ax.bar(positions, display[0], color=palette, width=.9)
    else:
        series = [column[np.isfinite(column)] for column in display.T]
        boxes = ax.bxp([matlab_box_stats(column) for column in series], positions=positions,
                       patch_artist=True, showfliers=False, widths=.9)
        for patch, color in zip(boxes['boxes'], palette):
            patch.set_facecolor(color)
        for median in boxes['medians']:
            median.set_color('black')
        rng = np.random.default_rng(42)
        for j in range(m):
            v = display[:, j]
            distance = np.abs(v-np.nanmean(v))
            width = np.nanmax(distance)-distance
            width = width/np.nanmax(width) if np.nanmax(width) > 0 else np.ones(len(v))
            ax.scatter(j+1+.7*(rng.random(len(v))-.5)*width, v, color=palette[j], edgecolor='black', s=32, zorder=3)
        ax.grid(axis='y', alpha=.2)
    ax.axhline(0, color='#7c8694', lw=.7)
    labels = [Path(p).stem.split('_')[0] for p in result['filesPET']]
    ax.set_xticks(positions, labels, rotation=90 if m > 1 else 0)
    metric = int(result['options'][1])
    ax.set_ylabel(["Fisher's z (Spearman rho)", "Fisher's z (Pearson r)", 'Standardized beta coefficient'][metric-1], fontweight='bold')
    if fdr and int(result['options'][0]) not in (4, 7):
        sig = np.asarray(result['p_exact_fdr_BH']).ravel() < .05
        finite = display[np.isfinite(display)]
        if finite.size:
            top = finite.max()+.04
            for j in np.flatnonzero(sig)[:m]:
                ax.text(j+1, top, '*', ha='center', fontsize=22)
            ax.set_ylim(top=top+.16)
    if not np.isfinite(values).all():
        ax.text(.01, .99, 'Non-finite coefficients omitted from plot', transform=ax.transAxes, va='top', fontsize=8)
    figure.tight_layout()
    return ax


def scatter_plot(figure, result, template_indices, data_indices, rank=False):
    figure.clear()
    ax = figure.add_subplot(111)
    palette = colors(len(template_indices))
    for j, template in enumerate(template_indices):
        for i, subject in enumerate(data_indices):
            x, y = result['data_PET'][template], result['data'][subject]
            valid = np.isfinite(x) & np.isfinite(y)
            x, y = x[valid], y[valid]
            if rank:
                x, y = stats.rankdata(x), stats.rankdata(y)
            label = Path(result['filesPET'][template]).stem if i == 0 else None
            ax.scatter(x, y, color=palette[j], edgecolor='black', linewidth=.5, s=30, label=label)
            if len(x) > 2 and np.ptp(x) > 0:
                grid, line, delta = scatter_fit(x, y)
                ax.plot(grid, line, color=palette[j], lw=2)
                ax.fill_between(grid, line-delta, line+delta, color=palette[j], alpha=.2)
    ax.set_xlabel('Rank data PET' if rank else 'Data PET')
    ax.set_ylabel('Rank data modality' if rank else 'Data modality')
    ax.grid(alpha=.2)
    if template_indices and data_indices:
        ax.legend(loc='lower right', fontsize=7)
    figure.tight_layout()
    return ax
