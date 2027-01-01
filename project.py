"""Estimate crack extension from nine measured growth rates. Python 3.10+, standard library only.
Run: python project.py       Tests: python -m unittest test_project.py
"""
import csv
import json
import math
import random
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SEED = 2004

def load_data():
    with (ROOT / 'data.csv').open() as f:
        return [{k: v if k == 'group' else float(v) for k, v in r.items()}
                for r in csv.DictReader(f)]

def physics(m, K=31.0):
    """Peng et al. Eq.1 + semiempirical Eq.2; Table 3. Output mm/s."""
    if not 0 < m < 1 or not math.isfinite(K) or K <= 0:
        raise ValueError('Require 0<m<1 and positive finite K')
    A = 55.38 * .001 / (2.67 * .00786 * 96500 * (1-m)) * (.2/.0008)**m
    return A * (4.1e-14 * K**4)**m

def features(row, slope=True):
    # A 0.1 change in m corresponds to one unit in the slope term.
    return [1., (row['m']-.8)/.1] if slope else [1.]

def dot(a, b):
    return sum(x*y for x, y in zip(a, b))

def inverse(A):
    n = len(A)
    M = [list(row)+[float(i==j) for j in range(n)] for i, row in enumerate(A)]
    for j in range(n):
        pivot = max(range(j,n), key=lambda i: abs(M[i][j]))
        M[j], M[pivot] = M[pivot], M[j]
        if abs(M[j][j]) < 1e-14:
            raise ValueError('Singular matrix')
        scale = M[j][j]
        M[j] = [v/scale for v in M[j]]
        for i in range(n):
            if i != j:
                scale = M[i][j]
                M[i] = [v-scale*w for v,w in zip(M[i],M[j])]
    return [r[n:] for r in M]

def cholesky(A):
    n=len(A); L=[[0.]*n for _ in range(n)]
    for i in range(n):
        for j in range(i+1):
            value=A[i][j]-sum(L[i][k]*L[j][k] for k in range(j))
            L[i][j]=math.sqrt(value) if i==j else value/L[j][j]
    return L

def log_rate_ratio(row):
    measured = row['CGR_mm_s']
    if not math.isfinite(measured) or measured <= 0:
        raise ValueError(f"Case {row.get('case', '?')}: CGR_mm_s must be positive and finite")
    return math.log(measured / physics(row['m']))

def fit(rows, slope=True, tau=1., a0=2., b0=.5):
    """Conjugate Bayesian regression on log(measured rate / physical rate).
    sigma² ~ InvGamma(a0,b0); beta|sigma² ~ Normal(0,sigma² tau² I).
    The prior sets the starting spread before any measurements enter the fit.
    """
    for name, value in (('tau', tau), ('a0', a0), ('b0', b0)):
        if not math.isfinite(value) or value <= 0:
            raise ValueError(f"Prior hyperparameter {name} must be positive and finite")
    p=2 if slope else 1
    X=[features(r,slope) for r in rows]
    y=[log_rate_ratio(r) for r in rows]
    precision=[[float(i==j)/tau**2+sum(x[i]*x[j] for x in X)
                for j in range(p)] for i in range(p)]
    V=inverse(precision)
    h=[sum(x[j]*v for x,v in zip(X,y)) for j in range(p)]
    mu=[dot(v,h) for v in V]
    b=b0+.5*(dot(y,y)-dot(mu,h))
    return dict(mu=mu,V=V,a=a0+len(y)/2,b=b,slope=slope,tau=tau)

def draw_parameters(post, n=4000, seed=SEED):
    rng=random.Random(seed); L=cholesky(post['V']); out=[]
    for _ in range(n):
        variance=1/rng.gammavariate(post['a'],1/post['b'])
        z=[rng.gauss(0,1) for _ in L]
        beta=[m+math.sqrt(variance)*dot(row,z) for m,row in zip(post['mu'],L)]
        out.append((beta,variance))
    return out

def _sorted_quantile(ordered, q):
    if not ordered:
        raise ValueError("Quantiles require at least one sample")
    if not 0 <= q <= 1:
        raise ValueError("Quantile probability must be between 0 and 1 inclusive")
    position = (len(ordered) - 1) * q
    lower = int(position)
    upper = min(lower + 1, len(ordered) - 1)
    return ordered[lower] + (position - lower) * (ordered[upper] - ordered[lower])

def quantile(values, q):
    return _sorted_quantile(sorted(values), q)

def summary(values):
    ordered = sorted(values)
    return {
        'low90': _sorted_quantile(ordered, .05),
        'median': _sorted_quantile(ordered, .5),
        'high90': _sorted_quantile(ordered, .95),
    }

def rate_samples(post, row, predictive=False, seed=SEED, n=4000):
    rng=random.Random(seed+1); x=features(row,post['slope']); base=physics(row['m'])
    return [base*math.exp(dot(beta,x)+(rng.gauss(0,math.sqrt(var)) if predictive else 0))
            for beta,var in draw_parameters(post,n,seed)]

def log_predictive_density(post,row):
    # Student-t density of log-rate, including unknown coefficients and variance.
    x=features(row,post['slope'])
    y=log_rate_ratio(row)
    nu=2*post['a']; mu=dot(post['mu'],x)
    s2=post['b']/post['a']*(1+dot(x,[dot(v,x) for v in post['V']]))
    return (math.lgamma((nu+1)/2)-math.lgamma(nu/2)-.5*math.log(nu*math.pi*s2)
            -(nu+1)/2*math.log1p((y-mu)**2/(nu*s2)))

def validate(rows,slope=True,tau=1.):
    groups = sorted({row['group'] for row in rows})
    if len(groups) < 2:
        raise ValueError("Held-out validation requires at least two chemistry groups")
    out=[]
    for group in groups:
        training=[r for r in rows if r['group']!=group]
        min_training_m = min(row['m'] for row in training)
        max_training_m = max(row['m'] for row in training)
        post=fit(training,slope,tau)
        for r in rows:
            if r['group']!=group:
                continue
            band=summary(rate_samples(post,r,True,seed=SEED+int(r['case'])))
            # Use the analytic median for the point estimate and the draws for the interval.
            median=physics(r['m'])*math.exp(dot(post['mu'],features(r,slope)))
            out.append(dict(case=int(r['case']),group=group,observed=r['CGR_mm_s'],
                            prediction=median,low90=band['low90'],high90=band['high90'],
                            log_density=log_predictive_density(post,r),
                            outside_training_m_range=not (min_training_m <= r['m'] <= max_training_m)))
    errors=[math.log10(r['prediction']/r['observed']) for r in out]
    metrics=dict(log10_RMSE=math.sqrt(sum(e*e for e in errors)/len(out)),
                 coverage90=sum(r['low90']<=r['observed']<=r['high90'] for r in out)/len(out),
                 mean_log_predictive_density=sum(r['log_density'] for r in out)/len(out))
    return out,metrics

def integrate_segments(rates, durations_hours, step_hours=1.):
    """RK4 for da/dt=v(condition,beta), frozen K and constant conditions per segment.
    Segments end exactly at switches. State is crack EXTENSION in mm, a(0)=0.
    """
    if not math.isfinite(step_hours) or step_hours<=0 or len(rates)!=len(durations_hours):
        raise ValueError('Invalid integration settings')
    a=0.; time=0.; history=[(time,a)]
    for v,duration in zip(rates,durations_hours):
        if not math.isfinite(v) or v<0 or not math.isfinite(duration) or duration<0:
            raise ValueError('Invalid rate or duration')
        segment_start = time
        elapsed = 0.
        step = 1
        while elapsed < duration:
            endpoint = min(step * step_hours, duration)
            h = endpoint - elapsed
            k1=k2=k3=k4=v  # Constant in a and time inside this segment.
            a+=h*3600*(k1+2*k2+2*k3+k4)/6
            elapsed = endpoint
            time = segment_start + elapsed
            history.append((time, a))
            step += 1
    return history

def trajectories(post, rows):
    # The switch is hypothetical. Each segment uses one complete published chemistry case.
    cases = {}
    for row in rows:
        case = row['case']
        if case in (1, 9):
            if case in cases:
                raise ValueError(f"Duplicate trajectory input for case {case:g}")
            cases[case] = row
    for case in (1, 9):
        if case not in cases:
            raise ValueError(f"Missing trajectory input for case {case}")
    specs = {
        'case_1_constant': ([1], [100]),
        'case_9_constant': ([9], [100]),
        'case_9_to_1_at_50h': ([9, 1], [50, 50]),
    }
    out = []
    parameter_draws = draw_parameters(post, n=2000)
    rates_by_case = {}
    for case, row in cases.items():
        base_rate = physics(row['m'])
        x = features(row, post['slope'])
        rates_by_case[case] = [base_rate * math.exp(dot(beta, x)) for beta, _ in parameter_draws]
    for name, (schedule, durations) in specs.items():
        # Match the same posterior draw across every segment of a path.
        segment_rates = zip(*(rates_by_case[case] for case in schedule))
        paths = [integrate_segments(rates, durations, 5) for rates in segment_rates]
        for i in range(len(paths[0])):
            out.append(dict(scenario=name,hours=paths[0][i][0],**summary([p[i][1] for p in paths])))
    return out

def write_csv(name, rows):
    with (ROOT/'results'/name).open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)

def make_svg(rows):
    colors=['#0f766e','#c2410c','#4338ca']; names=list(dict.fromkeys(r['scenario'] for r in rows))
    ymax=max(r['high90'] for r in rows)*1.1
    x=lambda t:80+6.5*t
    y=lambda a:390-310*a/ymax
    parts=['<svg xmlns="http://www.w3.org/2000/svg" width="850" height="540" viewBox="0 0 850 540" role="img" aria-labelledby="title desc">',
           '<title id="title">Simulated crack extension over 100 hours</title>',
           '<desc id="desc">Nine measured crack-growth rates inform forecasts for three hypothetical chemistry schedules. '
           'The lines show median simulated extension in millimeters.</desc>',
           '<rect width="850" height="540" fill="white"/>',
           '<g font-family="Arial" fill="#172033"><text x="45" y="30" font-size="22">Simulated crack extension over 100 hours</text>',
           '<text x="45" y="54" font-size="13">Bands show the central 90% of simulated median growth paths at fixed K = 31 MPa√m.</text>']
    for j in range(5):
        value=ymax*j/4; yy=y(value)
        parts.append(f'<line x1="80" x2="730" y1="{yy}" y2="{yy}" stroke="#dce2e8"/><text x="12" y="{yy+4}" font-size="12">{value:.3f}</text>')
    for t in range(0,101,20):
        parts.append(f'<text x="{x(t)-8}" y="412" font-size="12">{t}</text>')
    for name,color in zip(names,colors):
        pts=[r for r in rows if r['scenario']==name]
        polygon=' '.join(f'{x(r["hours"])},{y(r["low90"])}' for r in pts)+ ' '+ ' '.join(f'{x(r["hours"])},{y(r["high90"])}' for r in reversed(pts))
        line=' '.join(f'{x(r["hours"])},{y(r["median"])}' for r in pts)
        parts.extend([f'<polygon points="{polygon}" fill="{color}" opacity="0.12"/>',f'<polyline points="{line}" fill="none" stroke="{color}" stroke-width="3"/>'])
    parts.append('<text x="355" y="437" font-size="14">Elapsed time (hours)</text><text x="12" y="78" font-size="12">mm</text>')
    labels = {'case_1_constant': 'Case 1 throughout', 'case_9_constant': 'Case 9 throughout',
             'case_9_to_1_at_50h': 'Case 9 for 50 hours, then case 1'}
    for j,(name,color) in enumerate(zip(names,colors)):
        parts.append(f'<text x="80" y="{467+22*j}" font-size="13" fill="{color}">{labels[name]}</text>')
    parts.append('</g></svg>')
    (ROOT/'results'/'trajectories.svg').write_text(''.join(parts), encoding='utf-8')

def main():
    rows=load_data(); (ROOT/'results').mkdir(exist_ok=True); all_metrics={}
    for slope in [False,True]:
        for tau in [.5,1.,2.]:
            name=f'{"slope" if slope else "constant"}_prior_{tau}'
            predictions,metrics=validate(rows,slope,tau)
            write_csv(name+'_heldout.csv',predictions); all_metrics[name]=metrics
    post=fit(rows); bands=[]
    for row in rows:
        for predictive in [False,True]:
            bands.append(dict(case=int(row['case']),type='new_rate_predictive' if predictive else 'latent_rate',
                              **summary(rate_samples(post,row,predictive))))
    write_csv('rate_intervals.csv',bands)
    forecast=trajectories(post,rows); write_csv('trajectories.csv',forecast); make_svg(forecast)
    (ROOT/'results'/'posterior.json').write_text(json.dumps(post,indent=2))
    (ROOT/'results'/'validation.json').write_text(json.dumps(all_metrics,indent=2))
    ident=dict(parameter='delta in (K/31)^delta',design_column=[math.log(31/31)]*len(rows),
               conclusion='Every case starts at K = 31, so changing the extra exponent leaves every predicted rate the same. Its independent prior therefore also gives its posterior.')
    (ROOT/'results'/'identifiability.json').write_text(json.dumps(ident,indent=2))
    print(json.dumps(all_metrics,indent=2))

if __name__=='__main__':
    main()
