import json, math, os, statistics

def med(xs):
    return statistics.median(xs)

def split_floor(ts, vs):
    n0 = len(vs)
    idx = list(range(n0))
    first = True
    while True:
        lg = sorted((math.log10(vs[i]), i) for i in idx)
        found = None
        for k in range(len(lg) - 1):
            if lg[k+1][0] - lg[k][0] >= 0.15:
                found = k
                break
        if found is None:
            return idx
        lower = [i for _, i in lg[:found+1]]
        upper = [i for _, i in lg[found+1:]]
        med_lo = med([vs[i] for i in lower])
        med_hi = med([vs[i] for i in upper])
        ratio = med_lo / med_hi if med_hi else 1.0
        t_first_upper = min(ts[i] for i in upper)
        interleaved = any(ts[i] > t_first_upper for i in lower)
        # A lone high outlier (isolated sensor glitch) must never drop the
        # whole series: if the upper group is a small minority AND a large
        # share of the lower group lies after it, the upper group is spikes
        # inside the main series, not a later active phase — do not split.
        # (A few dropout floor readings inside a genuine active tail do not
        # trigger this: their share of the lower group stays small.)
        # Use a robust reference time for the upper group (lower quartile of
        # its times) so one boosted mid-series reading cannot poison it.
        ut = sorted(ts[i] for i in upper)
        t_ref = ut[len(ut)//4]
        n_after = sum(1 for i in lower if ts[i] > t_ref)
        frac_after = n_after / len(lower) if lower else 0.0
        if frac_after >= 0.25 and len(upper) < 0.25 * len(idx):
            return idx
        # accept split if clearly lower (ratio <= 0.15) or interleaved minority
        if ratio > 0.15 and not (interleaved and len(lower) <= 0.5 * len(idx)):
            return idx
        if not first:
            if ratio > 0.1 and len(lower) > 0.05 * n0:
                return idx
        idx = sorted(upper)
        first = False

def glitch_flags(ts, ys):
    n = len(ys)
    flags = [False]*n
    for i in range(n):
        neigh = [ys[j] for j in range(max(0,i-3), min(n,i+4)) if j != i]
        if len(neigh) < 3: continue
        if abs(ys[i]-med(neigh)) > 0.30:
            flags[i] = True
    return flags

def rolling_med(ys, w=7):
    n = len(ys); half = w//2; out = []
    for i in range(n):
        lo = max(0, i-half); hi = min(n, i+half+1)
        out.append(med(ys[lo:hi]))
    return out

def theil_sen(xs, ys):
    slopes = []
    m = len(xs)
    for i in range(m):
        for j in range(i+1, m):
            if xs[j] > xs[i]:
                slopes.append((ys[j]-ys[i])/(xs[j]-xs[i]))
    if not slopes: return 0.0, 0.0
    s = med(slopes)
    inter = med([yy - s*xx for xx, yy in zip(xs, ys)])
    return s, inter

def lsq(xs, ys):
    n = len(xs)
    mx = sum(xs)/n; my = sum(ys)/n
    sxx = sum((x-mx)**2 for x in xs)
    if sxx == 0: return 0.0, my
    sxy = sum((x-mx)*(y-my) for x, y in zip(xs, ys))
    b = sxy/sxx
    return b, my - b*mx

def binned(ts, ys, nb=12):
    if not ts: return [], []
    t0, t1 = ts[0], ts[-1]
    if t1 == t0: return [t0], [med(ys)]
    bx, by = [], []
    for b in range(nb):
        a = t0 + b*(t1-t0)/nb; z = t0 + (b+1)*(t1-t0)/nb
        vals = [yy for tt, yy in zip(ts, ys) if a <= tt < z or (b == nb-1 and tt == t1)]
        if vals:
            bx.append((a+z)/2); by.append(med(vals))
    return bx, by

def changepoint_step(t, ms):
    bx, by = binned(t, ms, 40)
    B = len(bx)
    if B < 8: return None
    best = None
    for k in range(3, B-2):
        tau = bx[k]
        c0 = med(by[:k]); c1 = med(by[k:])
        cost = sum(abs(v - c0) for v in by[:k]) + sum(abs(v - c1) for v in by[k:])
        if best is None or cost < best[0]:
            best = (cost, tau)
    return best[1] if best else None

def changepoint_rise(t, ms, nb=40):
    bx, by = binned(t, ms, nb)
    B = len(bx)
    if B < 8: return None, {}
    best = None
    for k in range(3, B-2):
        tau = bx[k]
        pre = by[:k]; post_x = bx[k:]; post_y = by[k:]
        c0 = med(pre)
        b1, a1 = lsq(post_x, post_y)
        cost_log = sum(abs(v - c0) for v in pre) + sum(abs(v - (a1 + b1*x)) for x, v in zip(post_x, post_y))
        pv = [10**v for v in post_y]
        b2, a2 = lsq(post_x, pv)
        cost_lin = sum(abs(v - c0) for v in pre)
        for x, v in zip(post_x, post_y):
            pred = max(a2 + b2*x, 1e-12)
            cost_lin += abs(v - math.log10(pred))
        for cost, space, b, a in ((cost_log, "log", b1, a1), (cost_lin, "lin", b2, a2)):
            if best is None or cost < best[0]:
                best = (cost, tau, space, b, a, c0, k)
    if best is None: return None, {}
    cost, tau, space, b, a, c0, k = best
    return tau, {"cp_space": space, "cp_cost": round(cost,3), "cp_k": k}

def refine_cross(t, y, m, onset_idx, L0, L1):
    mid = 0.5*(L0+L1)
    n = len(t)
    m3 = rolling_med(y, 3)
    for i in range(max(1, onset_idx-8), n):
        if y[i] >= mid:
            nxt = [m3[j] for j in range(i+1, min(n, i+4))]
            if len(nxt) >= 2 and med(nxt) >= mid:
                if i > 0 and y[i-1] < mid:
                    f = (mid - y[i-1]) / (y[i] - y[i-1]) if y[i] != y[i-1] else 0.0
                    f = max(0.0, min(1.0, f))
                    return t[i-1] + f*(t[i]-t[i-1])
                return t[i]
    return t[onset_idx]

def refine_rise(t, y, m, onset_idx, L0b):
    tau, diag = changepoint_rise(t, m)
    if tau is None:
        return t[onset_idx], diag
    bx, by = binned(t, m, 40)
    post = [(x, v) for x, v in zip(bx, by) if x >= tau]
    onset_line = tau
    if len(post) >= 3:
        px = [x for x, _ in post]; py = [v for _, v in post]
        if diag.get("cp_space") == "lin":
            pv = [10**v for v in py]
            b, a = lsq(px, pv)
            if b > 0:
                onset_line = (10**L0b - a) / b
        else:
            b, a = lsq(px, py)
            if b > 0:
                onset_line = (L0b - a) / b
    onset_line = max(t[0], min(t[-1], onset_line))
    thr = L0b + 0.07
    dip = None
    for i in range(len(t)):
        if y[i] <= thr and all(y[j] > thr for j in range(i+1, len(t))):
            dip = i
    dip_onset = None
    if dip is not None and dip+1 < len(t):
        f = (thr - y[dip]) / (y[dip+1] - y[dip]) if y[dip+1] != y[dip] else 0.0
        f = max(0.0, min(1.0, f))
        dip_onset = t[dip] + f*(t[dip+1]-t[dip])
    diag["onset_line"] = round(onset_line, 3)
    diag["tau_bin"] = round(tau, 3)
    diag["dip_onset"] = None if dip_onset is None else round(dip_onset, 3)
    if dip_onset is not None and abs(dip_onset - onset_line) <= 4:
        return dip_onset, diag
    if abs(onset_line - tau) > 12:
        return tau, diag
    return onset_line, diag

def rule_c(t, y, gf, L0, sig):
    n = len(t)
    dc = max(0.07, 3*sig)
    idx = [i for i in range(n) if not gf[i]]
    if len(idx) < 8:
        return None, None
    for k in range(5, 1, -1):
        if len(idx) < k + 5: continue
        tail = idx[-k:]
        pre = idx[:-k]
        if len(pre) < 5: continue
        if all(y[i] >= L0 + dc for i in tail):
            pre_tail = pre[-5:]
            if med([y[i] for i in pre_tail]) - L0 > 0.05:
                continue
            if len(tail) >= 4:
                h = len(tail)//2
                if med([y[i] for i in tail[:h]]) - med([y[i] for i in tail[-h:]]) > 0.08:
                    return "no_change", None
            early = med(y[:10])
            if abs(med([y[i] for i in tail]) - early) <= 0.07 and t[9] - t[0] >= 3:
                return "no_change", None
            pre_last_t = t[tail[0]-1] if tail[0] > 0 else t[0]
            first_tail_t = t[tail[0]]
            midp = 0.5*(pre_last_t + first_tail_t)
            if t[-1] - midp < 7:
                return "insufficient_data", None
    return None, None

def classify(ts, vs):
    act = split_floor(ts, vs)
    t = [ts[i] for i in act]; v = [vs[i] for i in act]
    y = [math.log10(x) for x in v]
    n = len(t)
    if n < 15:
        return "insufficient_data", None, {"n_active": n}
    if t[-1] - t[0] < 14:
        return "insufficient_data", None, {"n_active": n, "span": round(t[-1]-t[0],1)}
    gf = glitch_flags(t, y)
    m = rolling_med(y, 7)
    m3 = rolling_med(y, 3)
    resid = [abs(y[i]-m[i]) for i in range(n)]
    sig = 1.4826 * med(resid) if resid else 0.03
    w0 = sorted(y[:min(20, n)])
    kdrop = len(w0)//4
    L0 = med(w0[:len(w0)-kdrop]) if len(w0)-kdrop >= 3 else med(w0)
    k30 = max(5, int(0.3*n))
    srt = sorted(m[:k30])
    cyc_est = srt[int(0.9*(len(srt)-1))] - srt[int(0.1*(len(srt)-1))]
    big_bump = max(0.15, 1.2*cyc_est)
    delta = 0.05
    onset_idx = None
    i = 0
    while i < n:
        if i < 6 or t[i-1] - t[0] < 10 or n - i < 7 or t[-1] - t[i] < 14:
            i += 1; continue
        fwd = med(m[i:min(n, i+5)])
        if fwd - L0 < delta:
            i += 1; continue
        bwd = med(m[max(0, i-5):i])
        abrupt = (fwd - bwd) >= 0.04
        fwd10 = med(m[i:min(n, i+10)])
        large = (fwd10 - L0) >= max(0.12, 1.5*cyc_est)
        if not (abrupt or large):
            i += 1; continue
        ret = None
        for j in range(i+1, n-2):
            if t[j] - t[i] < 2: continue
            if m[j] <= L0 + delta/2 and m[j+1] <= L0 + delta/2 and m[j+2] <= L0 + delta/2:
                ret = j; break
        if ret is None:
            onset_idx = i; break
        peak_dev = max(m3[i:ret+1]) - L0
        if peak_dev >= big_bump:
            onset_idx = i; break
        i = ret
    info = {"n_active": n, "span": round(t[-1]-t[0],1), "L0": round(10**L0,4),
            "sigma": round(sig,4), "max_smooth_dev": round(max(m)-L0,4),
            "cyc_est": round(cyc_est,3)}
    if onset_idx is None:
        lab, onset = rule_c(t, y, gf, L0, sig)
        info["rule_c"] = lab
        if lab:
            return lab, onset, info
        return "no_change", None, info
    L0b = med(y[:onset_idx])
    post_t = t[onset_idx:]; post_y = y[onset_idx:]
    post_m = m[onset_idx:]
    post_m3 = m3[onset_idx:]
    pspan = post_t[-1] - post_t[0]
    def seg_med(f0, f1):
        a = post_t[0] + f0*pspan; b = post_t[0] + f1*pspan
        vals = [yy for tt, yy in zip(post_t, post_y) if a <= tt <= b]
        return med(vals) if vals else None
    L_early = seg_med(0.0, 0.25)
    L_mid = seg_med(0.5, 0.75)
    L_late = seg_med(0.75, 1.0)
    L_peak = max(post_m3)
    info.update({"onset_idx": onset_idx, "t_onset_detect": round(post_t[0],2),
                 "L0b": round(10**L0b,4), "L_early": round(10**L_early,4) if L_early is not None else None,
                 "L_mid": round(10**L_mid,4) if L_mid is not None else None,
                 "L_late": round(10**L_late,4) if L_late is not None else None,
                 "L_peak": round(10**L_peak,4)})
    # --- spike test ---
    decline = L_peak - L_late
    recovered = (L_late - L0b)
    mid_level = L0b + 0.5*(L_peak - L0b)
    pk = max(range(len(post_m3)), key=lambda k: post_m3[k])
    elev = [k for k in range(len(post_y)) if post_y[k] >= mid_level]
    run_n = 0; run_days = 0.0
    if elev:
        seed = min(elev, key=lambda k: abs(k - pk))
        cl = [seed]
        j = seed
        while True:
            nxt = [k for k in elev if k > j and post_t[k] - post_t[j] < 5]
            if not nxt: break
            j = nxt[0]; cl.append(j)
        j = seed
        while True:
            prv = [k for k in elev if k < j and post_t[j] - post_t[k] < 5]
            if not prv: break
            j = prv[-1]; cl.append(j)
        cl = sorted(cl)
        run_n = len(cl)
        run_days = post_t[cl[-1]] - post_t[cl[0]]
    # decay test: spike plateau is flat; a transient decays across its cluster
    decay = 0.0
    if run_n >= 6:
        cl_sorted = sorted(cl)
        h3 = max(2, len(cl_sorted)//3)
        first3 = med([post_y[k] for k in cl_sorted[:h3]])
        last3 = med([post_y[k] for k in cl_sorted[-h3:]])
        decay = first3 - last3
    info.update({"decline": round(decline,3), "recovered": round(recovered,3),
                 "run_days": round(run_days,1), "run_n": run_n, "decay": round(decay,3)})
    is_bump = (decline >= 0.10 and recovered <= max(0.15, 0.5*(L_peak - L0b))
               and min(post_m3[pk:]) <= mid_level)
    spike_ok = (decline >= 0.10 and recovered <= max(0.15, 0.5*(L_peak - L0b))
                and run_days >= 1.5 and run_n >= 3 and (L_peak - L0b) >= 0.15
                and decay <= 0.08)
    if spike_ok:
        onset = refine_cross(t, y, m, onset_idx, L0b, L_peak)
        return "spike_recovery", onset, info
    if is_bump:
        return "no_change", None, info
    # --- rise test ---
    cut = post_t[0] + 0.4*pspan
    seg = [(tt, yy) for tt, yy in zip(post_t, post_y) if tt >= cut]
    bx, by = binned([tt for tt, _ in seg], [yy for _, yy in seg], 12)
    slope = 0.0
    if len(bx) >= 4 and (bx[-1]-bx[0]) >= 0.4*pspan:
        slope, _ = theil_sen(bx, by)
    rise_total = slope * (post_t[-1] - cut)
    rise_mid_late = (L_late - L_mid) if (L_late is not None and L_mid is not None) else 0.0
    rise_early_late = (L_late - L_early) if (L_late is not None and L_early is not None) else 0.0
    info.update({"slope": round(slope,5), "rise_total": round(rise_total,3),
                 "rise_mid_late": round(rise_mid_late,3), "rise_early_late": round(rise_early_late,3)})
    if rise_total > 0.12 or rise_mid_late > 0.12 or rise_early_late > 0.35:
        onset, diag = refine_rise(t, y, m, onset_idx, L0b)
        info["rise_diag"] = diag
        return "sustained_rise", onset, info
    # --- step ---
    L1 = seg_med(0.6, 1.0)
    onset_mid = refine_cross(t, y, m, onset_idx, L0b, L1)
    onset_cp = changepoint_step(t, m)
    info["onset_mid"] = round(onset_mid, 3)
    info["onset_cp"] = None if onset_cp is None else round(onset_cp, 3)
    if onset_cp is not None and abs(onset_cp - onset_mid) <= 4:
        onset = onset_mid
    elif onset_cp is not None:
        onset = onset_cp
    else:
        onset = onset_mid
    return "step_stable", onset, info

def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(in_dir, name), "r", encoding="utf-8") as f:
            d = json.load(f)
        ts = d["timestamps"]
        label, onset, _info = classify(ts, d["values"])
        if label in ("no_change", "insufficient_data"):
            onset = None
        elif onset is not None:
            onset = max(ts[0], min(ts[-1], float(onset)))
        out = {"label": label, "onset_time": onset}
        stem = name[:-3]
        with open(os.path.join(out_dir, stem + ".out"), "w", encoding="utf-8") as f:
            f.write(json.dumps(out, separators=(",", ":")) + "\n")

if __name__ == "__main__":
    main()
