# Vibration trend classification and onset estimation.
# Reads each /input/<id>.in (JSON: timestamps, values), writes
# /output/<id>.out (JSON: label, onset_time). Pure stdlib, log-space.
import json, math, os, sys
from bisect import bisect_left

def med(a):
    a = sorted(a)
    n = len(a)
    return a[n // 2] if n % 2 else 0.5 * (a[n // 2 - 1] + a[n // 2])

def classify(ts, vs):
    n = len(ts)
    y = [math.log(v) for v in vs]
    # ---- split off the floor readings (inactive low readings) ----
    # Split the sorted log-values at their largest gap. The points below it
    # that sit at the below-group's own level are the floor — unless the
    # split is really a step: two substantial, time-disjoint groups, the
    # lower one not at a floor-like absolute level.
    order = sorted(range(n), key=lambda i: y[i])
    sy = [y[i] for i in order]
    floor_idx = set()
    gap, gp = 0.0, -1
    for i in range(1, n):
        if sy[i] - sy[i - 1] > gap:
            gap, gp = sy[i] - sy[i - 1], i
    if gp > 0 and gap >= 0.4:
        below, above = sy[:gp], sy[gp:]
        bmed, amed = med(below), med(above)
        if amed - bmed >= 0.75:
            bt_ = [ts[order[i]] for i in range(gp)]
            at_ = [ts[order[i]] for i in range(gp, n)]
            inter = sum(1 for t in bt_ if at_[0] <= t <= at_[-1]) / max(1, len(bt_))
            step_guard = (inter < 0.2 and len(below) >= 15 and len(above) >= 7
                          and bt_[-1] - bt_[0] >= 0 and (max(bt_) - min(bt_)) >= 14
                          and (max(at_) - min(at_)) >= 14 and bmed > math.log(0.2))
            if not step_guard:
                cap = bmed + 0.75
                floor_idx = set(order[i] for i in range(gp) if sy[i] <= cap)
    act = [(ts[i], y[i]) for i in range(n) if i not in floor_idx]
    # ---- rules A and B: insufficient data ----
    if len(act) < 15:
        return 'insufficient_data', None
    ta = [p[0] for p in act]
    ya = [p[1] for p in act]
    if ta[-1] - ta[0] < 14:
        return 'insufficient_data', None
    span = ta[-1] - ta[0]
    # ---- binned robust baseline (median per bin, rolling median) ----
    w = min(3.0, max(0.25, span / 240.0))
    nb = int(span / w) + 1
    bins = [[] for _ in range(nb)]
    for t, v in act:
        bins[min(nb - 1, int((t - ta[0]) / w))].append(v)
    bt, bv = [], []
    for i, b in enumerate(bins):
        if b:
            bt.append(ta[0] + (i + 0.5) * w)
            bv.append(med(b))
    m = len(bv)
    # rolling median over a time half-window (kills daily/weekly cycles)
    half = min(21.0, max(4.0, span / 24.0))
    sm = []
    for i in range(m):
        lo = bisect_left(bt, bt[i] - half)
        hi = bisect_left(bt, bt[i] + half)
        sm.append(med(bv[lo:max(hi, i + 1)]))
    # upper-envelope curve (rolling 75th percentile of bin medians): a
    # narrow spike is invisible to the median curve at sparse sampling
    env = []
    for i in range(m):
        lo = bisect_left(bt, bt[i] - 5.0)
        hi = bisect_left(bt, bt[i] + 5.0)
        seg = sorted(bv[lo:max(hi, i + 1)])
        env.append(seg[int(0.75 * (len(seg) - 1))])
    def spike_env():
        if m < 5:
            return None
        pk = max(range(m), key=lambda i: env[i])
        peak_e = env[pk]
        if peak_e - L0 < max(0.35, 2.5 * delta):
            return None
        end_e = med([env[i] for i in range(m) if bt[i] >= ta[0] + 0.8 * span])
        if end_e - L0 > 0.45 * (peak_e - L0):
            return None
        if peak_e - end_e < 0.30:
            return None
        # recovery: the envelope falls back within 15 days after the peak
        rec = [env[i] for i in range(m) if bt[pk] < bt[i] <= bt[pk] + 15.0]
        if not rec or min(rec) > L0 + 0.55 * (peak_e - L0):
            return None
        # onset: first bin of the climb into the peak
        j = pk
        while j > 0 and env[j - 1] > L0 + 0.35 * (peak_e - L0):
            j -= 1
        og = bisect_left(ta, bt[j] - 0.5 * w)
        if og >= len(ta):
            return None
        pre_s = act[:og]
        post_s = act[og:]
        if len(pre_s) < 6 or pre_s[-1][0] - pre_s[0][0] < 10:
            return None
        if len(post_s) < 7 or post_s[-1][0] - post_s[0][0] < 14:
            return None
        if og > 0 and ta[og] - ta[og - 1] <= 6.0 and ya[og] >= L0 + 0.5 * delta:
            return 0.5 * (ta[og - 1] + ta[og])
        return ta[og]
    # noise from residuals to the smoothed baseline
    res = []
    for t, v in act:
        j = bisect_left(bt, t)
        if j == 0:
            base = sm[0]
        elif j >= m:
            base = sm[-1]
        else:
            base = sm[j] if bt[j] - t < t - bt[j - 1] else sm[j - 1]
        res.append(v - base)
    rmed = med(res)
    mad = med([abs(r - rmed) for r in res])
    sigma = 1.4826 * mad
    delta = max(0.13, 2.2 * sigma)
    # baseline level: median of the (unsmoothed) bin medians over the head
    head = [bv[i] for i in range(m) if bt[i] <= ta[0] + max(14.0, 0.3 * span)]
    L0 = med(head) if head else bv[0]
    eff = delta
    # ---- departure candidates: a smoothed crossing that stays up ----
    # A candidate is accepted when the curve stays elevated for the next
    # 10 days. The onset is then walked back to the start of the run of
    # bins that led into the crossing.
    # slope of the smoothed curve over a trailing ~8 day window
    slope = [0.0] * m
    for i in range(m):
        j0 = bisect_left(bt, bt[i] - 8.0)
        if bt[i] > bt[j0]:
            slope[i] = (sm[i] - sm[j0]) / (bt[i] - bt[j0])
    def onset_for(ci):
        # walk back from the crossing while the climb's slope stays a
        # good fraction of the slope just after the crossing; the knee
        # where the slope dies out is the onset. Returns (gate index,
        # output index) into the active series.
        fwd_s = [slope[k] for k in range(m) if bt[ci] <= bt[k] <= bt[ci] + 10.0]
        sref = med(fwd_s) if fwd_s else 0.0
        sthr = max(0.35 * sref, 0.0035)
        j = ci
        while j > 0 and sm[j - 1] > L0 + 0.35 * eff and slope[j - 1] >= sthr:
            j -= 1
        t0 = bt[j] - 0.5 * w
        og = bisect_left(ta, t0)
        return og, min(og, len(ta) - 1)
    chosen = None
    chosen_out = None
    for ci in range(m):
        if sm[ci] < L0 + eff:
            continue
        fwd = [sm[k] for k in range(m) if bt[ci] <= bt[k] <= bt[ci] + 10.0]
        if not fwd or med(fwd) < L0 + 0.85 * eff:
            continue
        og, oi = onset_for(ci)
        if og >= 6 and ta[og - 1] - ta[0] >= 10:
            chosen, chosen_out = og, oi
            break
        # a tail-only candidate is judged by rule C below, not skipped
        if len(ta) - og <= 7 and og < len(ta):
            chosen, chosen_out = og, oi
            break
    if chosen is None:
        sp = spike_env()
        if sp is not None:
            return 'spike_recovery', sp
        # rule C on the raw tail: the last active readings are a short
        # elevated run at the very end that the smoothed curve is too
        # blunt to register
        thr_c = L0 + max(0.3, 2.0 * delta)
        k = len(act)
        while k > 0 and ya[k - 1] >= thr_c:
            k -= 1
        cnt = len(act) - k
        if 2 <= cnt <= 5 and k > 0 and ya[k - 1] < L0 + 0.5 * (thr_c - L0):
            mid = 0.5 * (ta[k - 1] + ta[k])
            earlier_high = any(bv[i] >= thr_c - 0.1 for i in range(m) if bt[i] < ta[k] - 1)
            decaying = ya[-1] < ya[k] - 0.3 and ya[-1] < L0 + 0.5 * (thr_c - L0)
            if ta[-1] - mid < 7 and not earlier_high and not decaying:
                return 'insufficient_data', None
        return 'no_change', None
    oi = chosen
    # the true onset lies between the last baseline reading and the
    # first departed one; the midpoint centres the error when the gate
    # reading is itself departed and the sampling gap there is small
    if (chosen_out > 0 and ta[chosen_out] - ta[chosen_out - 1] <= 6.0
            and ya[chosen_out] >= L0 + 0.5 * eff):
        onset = 0.5 * (ta[chosen_out - 1] + ta[chosen_out])
    else:
        onset = ta[chosen_out]
    pre = act[:oi]
    post = act[oi:]
    # ---- rule C: only a short elevated tail at the very end ----
    # count elevated readings that belong to a run of >= 2 (a lone glitch
    # is a run of 1 and never counts)
    elev = 0
    k = oi
    while k < len(act):
        if ya[k] >= L0 + 0.7 * delta:
            j = k
            while j < len(act) and ya[j] >= L0 + 0.7 * delta:
                j += 1
            if j - k >= 2:
                elev += j - k
            k = j
        else:
            k += 1
    if 2 <= elev <= 5 and pre:
        mid = 0.5 * (pre[-1][0] + post[0][0])
        if ta[-1] - mid < 7:
            return 'insufficient_data', None
    # ---- confirmation gates ----
    if len(pre) < 6 or (pre and pre[-1][0] - pre[0][0] < 10) or len(post) < 7 or (post and post[-1][0] - post[0][0] < 14):
        return 'no_change', None
    # ---- shape ----
    post_sm = [sm[i] for i in range(m) if bt[i] >= onset]
    if not post_sm:
        post_sm = [sm[-1]]
    end_level = med([sm[i] for i in range(m) if bt[i] >= ta[0] + 0.8 * span]) if m else sm[-1]
    peak = sorted(post_sm)[int(0.9 * (len(post_sm) - 1))]
    third = max(1, len(post_sm) // 3)
    mid_level = med(post_sm[third:2 * third]) if len(post_sm) >= 3 else med(post_sm)
    last_level = med(post_sm[-third:])
    if peak - end_level >= 0.28 and end_level - L0 <= 0.45 * (peak - L0):
        return 'spike_recovery', onset
    sp = spike_env()
    if sp is not None:
        return 'spike_recovery', sp
    if last_level - mid_level >= 0.10:
        return 'sustained_rise', onset
    return 'step_stable', onset

def main():
    idir = os.environ.get('MAKEFUN_INPUT_DIR', '/input')
    odir = os.environ.get('MAKEFUN_OUTPUT_DIR', '/output')
    os.makedirs(odir, exist_ok=True)
    for name in sorted(os.listdir(idir)):
        if not name.endswith('.in'):
            continue
        with open(os.path.join(idir, name), encoding='utf-8') as f:
            data = json.load(f)
        label, onset = classify(data['timestamps'], data['values'])
        out = {'label': label, 'onset_time': onset}
        with open(os.path.join(odir, name[:-3] + '.out'), 'w', encoding='utf-8') as f:
            f.write(json.dumps(out) + '\n')

if __name__ == '__main__':
    main()
