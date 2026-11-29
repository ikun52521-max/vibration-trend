import json, math, os
from bisect import bisect_left

def med(a):
    a = sorted(a); n = len(a)
    return a[n // 2] if n % 2 else 0.5 * (a[n // 2 - 1] + a[n // 2])

def main():
    ind = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    outd = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    ins = sorted(f for f in os.listdir(ind) if f.endswith(".in"))
    name = ins[0]; stem = name[:-3]
    d = json.load(open(os.path.join(ind, name)))
    t = [float(x) for x in d["timestamps"]]; v = [float(x) for x in d["values"]]
    n = len(t)
    label, onset = classify(t, v)
    os.makedirs(outd, exist_ok=True)
    with open(os.path.join(outd, stem + ".out"), "w") as f:
        f.write(json.dumps({"label": label, "onset_time": onset}) + "\n")

def classify(t, v):
    n = len(t)
    # --- floor readings: tight low cluster separated by a large gap ---
    srt = sorted(v); m = med(v); thr = None
    lo_vals = [x for x in srt if x < 0.5 * m]
    if len(lo_vals) >= 3:
        best = (0, 0, 0.0)
        for k in range(len(srt) - 1):
            if srt[k] <= 0 and srt[k + 1] <= 0: continue
            if srt[k] < 0.5 * m and srt[k] > 0:
                r = srt[k + 1] / srt[k]
                if r > best[2]: best = (k, k + 1, r)
        if best[2] >= 2.0:
            thr = math.sqrt(srt[best[0]] * srt[best[1]])
    act = list(range(n))
    if thr is not None:
        low = [i for i in range(n) if v[i] <= thr]
        if len(low) >= max(3, int(0.08 * n)):
            act = [i for i in range(n) if v[i] > thr]
        else:  # few low readings: only drop runs (floor blocks), keep isolated glitches
            keep = set(range(n))
            for i in low:
                nb = any(abs(t[j] - t[i]) <= 2.0 and v[j] <= thr
                         for j in range(max(0, i - 2), min(n, i + 3)) if j != i)
                if nb: keep.discard(i)
            act = sorted(keep)
    ta = [t[i] for i in act]; ya = [math.log(v[i]) for i in act]
    na = len(ta)
    if na < 15 or na < 1 or ta[-1] - ta[0] < 14:
        return "insufficient_data", None
    # robust noise from successive diffs
    diffs = sorted(abs(ya[i + 1] - ya[i]) for i in range(na - 1))
    sig = 1.4826 * med(diffs) if diffs else 0.1
    dep = max(0.12, 4.0 * sig / math.sqrt(10.0))
    # smoothed log series (rolling median of 5)
    sm = []
    for i in range(na):
        sm.append(med(ya[max(0, i - 2):min(na, i + 3)]))
    # --- earliest confirmed departure: 27-day pre window vs post windows,
    #     time-based with stride sampling so dense series behave like sparse ones ---
    def samp(lo, hi, cap):
        a = bisect_left(ta, lo); b = bisect_left(ta, hi)
        if b - a <= 0: return []
        st = max(1, (b - a) // cap)
        return ya[a:b:st]
    step = max(1, na // 2000)
    j0 = None; pre0 = post0 = 0.0; imm0 = 0.0; via_b = False
    for j in range(0, na, step):
        if j < 6 or na - j < 7: continue
        if ta[j - 1] - ta[0] < 10 or ta[-1] - ta[j] < 14: continue
        a = bisect_left(ta, ta[j] - 27, 0, j)
        if j - a < 6 or ta[j - 1] - ta[a] < 20: continue
        pre_v = samp(ta[j] - 27, ta[j], 200)
        pr = med(pre_v)
        pre_s = sorted(pre_v); q75 = pre_s[int(0.75 * (len(pre_s) - 1))]
        q25 = pre_s[int(0.25 * (len(pre_s) - 1))]
        im_v = samp(ta[j], ta[j] + 7, 100) or ya[j:j + 5]
        im = med(im_v); imm0 = im
        ps = ya[j:j + 15]
        pm_v = samp(ta[j], ta[j] + 14, 200)
        # the departure must start right at tau: first two readings elevated
        ok_i = j + 1 < na and ya[j] - pr > dep and ya[j + 1] - pr > dep
        trig_a = len(ps) >= 7 and med(ps) - pr > dep \
            and sum(1 for x in ps if x > q75) / len(ps) >= 0.8 \
            and med(ps) - pr > 1.3 * (q75 - q25)
        trig_b = len(pm_v) >= 5 and med(pm_v) - pr > dep \
            and sum(1 for x in pm_v if x > q75) / len(pm_v) >= 0.8 \
            and med(pm_v) - pr > 1.3 * (q75 - q25)
        if ok_i and (trig_a or trig_b):
            j0, pre0 = j, pr
            post0 = med(ps) if trig_a else med(pm_v)
            via_b = not trig_a
            break
    if j0 is None:
        # sparse series: fall back to last-15 pre window, large departures only
        big = max(dep, 0.30)
        for j in range(na):
            if j < 6 or na - j < 7: continue
            if ta[j - 1] - ta[0] < 10 or ta[-1] - ta[j] < 14: continue
            k = min(15, j)
            pr = med(ya[j - k:j]); po = med(ya[j:j + 15])
            im = med(ya[j:j + 5])
            pre_s = sorted(ya[j - k:j]); q75 = pre_s[int(0.75 * (len(pre_s) - 1))]
            pf = sum(1 for x in ya[j:j + 15] if x > q75) / max(1, min(15, na - j))
            inf = sum(1 for x in ya[j:j + 5] if x > q75) / max(1, min(5, na - j))
            if po - pr > big and im - pr > big and pf >= 0.8 and inf >= 0.6:
                j0, pre0, post0 = j, pr, po; break
    if j0 is None:
        return rule_c(ta, ya, dep) or ("no_change", None)
    # --- onset: midpoint bracketing the first confirmed departure ---
    oi = j0
    if via_b and med(ya[j0:j0 + 15]) - pre0 < dep:
        # slow rise: trigger lags onset; walk back while the smoothed level
        # stays clearly above baseline (capped at 10 days)
        thr_w = pre0 + 0.25 * (imm0 - pre0)
        b = j0
        while b > 0 and ta[j0] - ta[b - 1] <= 10 and sm[b - 1] > thr_w:
            b -= 1
        oi = b
    onset = (ta[oi - 1] + ta[oi]) / 2 if oi > 0 else ta[oi]
    onset = min(max(onset, t[0]), t[-1])
    # --- shape after onset ---
    post = ya[oi:]
    pk = max(sm[oi:]) if oi < na else post0
    k = max(3, min(10, len(post) // 4))
    end = med(post[-k:])
    # early vs late post thirds (by time)
    t0, t1 = ta[oi], ta[-1]; span = t1 - t0
    e = [ya[i] for i in range(oi, na) if ta[i] < t0 + span / 3]
    l = [ya[i] for i in range(oi, na) if ta[i] > t1 - span / 3]
    early = med(e) if len(e) >= 3 else med(post[:max(3, len(post) // 3)])
    late = med(l) if len(l) >= 3 else end
    if pk - pre0 > dep and (pk - late) >= 0.5 * (pk - pre0):
        return "spike_recovery", onset
    if late - early > 0.20:
        return "sustained_rise", onset
    return "step_stable", onset

def rule_c(ta, ya, dep):
    # unconfirmed upward tail at the very end -> insufficient_data
    na = len(ta)
    pre_all = ya[:-6] if na > 6 else []
    hi = 0.0
    if len(pre_all) >= 5:
        hi = max(med(pre_all[i:i + 5]) for i in range(len(pre_all) - 4))
    for k in range(2, 7):
        if na - k < 6: continue
        tail = ya[na - k:]; pre = ya[max(0, na - k - 15):na - k]
        if len(pre) < 6: continue
        pm = med(pre); tm = med(tail)
        if tm - pm <= dep: continue
        if tm <= hi + 0.05: continue  # return to an earlier high regime
        if sum(1 for x in tail[-3:] if x > pm + dep) < 2: continue
        midp = (ta[na - k - 1] + ta[na - k]) / 2
        if ta[-1] - midp < (7 if k <= 5 else 14):
            return ("insufficient_data", None)
    return None

if __name__ == "__main__":
    main()
