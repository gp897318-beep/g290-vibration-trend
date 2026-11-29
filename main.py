import json, math, bisect, os
from statistics import median

def fsplit(t, lg):
    n = len(t)
    srt = sorted(lg)
    gaps = sorted(((srt[i + 1] - srt[i], srt[i + 1], i + 1, n - i - 1)
                   for i in range(n - 1)), reverse=True)
    first = True
    for g, cut, nbelow, nabove in gaps:
        if g <= 0.15:
            break
        if (nabove < 5 and not (nabove >= 3 and g > 0.7)) or nbelow < 2:
            continue
        lo = [i for i in range(n) if lg[i] < cut]
        hi = [i for i in range(n) if lg[i] >= cut]
        lab = [0 if lg[i] < cut else 1 for i in range(n)]
        trans = sum(1 for a, b in zip(lab, lab[1:]) if a != b)
        lm = median([lg[i] for i in lo])
        hm = median([lg[i] for i in hi])
        hspan = t[hi[-1]] - t[hi[0]]
        hend = hi[-1] == n - 1
        ok = g > 0.45 and (trans >= 4 or (hspan < 14 and hend)
                           or lm < hm - 0.7)
        if not ok and first and g > 0.15 and trans >= 4 and lm < hm - 0.5:
            lt = sorted(t[i] for i in lo)
            ni = 0
            for i in hi:
                k = bisect.bisect_left(lt, t[i] - 2)
                if k < len(lt) and lt[k] <= t[i] + 2:
                    ni += 1
            ok = ni >= 0.5 * len(hi)
        first = False
        if ok:
            return hi
    return list(range(n))

def segsplit(bt, sm):
    m = len(sm)
    if m < 6:
        return [(0, m)]
    d = [abs(sm[i + 1] - sm[i]) for i in range(m - 1)]
    sig = max(1.4826 * median(d) / 1.4142, 0.015)
    pen = 3.0 * sig * sig * math.log(m)
    ps = [0.0]
    ps2 = [0.0]
    for y in sm:
        ps.append(ps[-1] + y)
        ps2.append(ps2[-1] + y * y)

    def sse(a, b):
        n = b - a
        s = ps[b] - ps[a]
        return ps2[b] - ps2[a] - s * s / n

    out = []

    def rec(a, b):
        if b - a < 6:
            out.append((a, b))
            return
        base = sse(a, b)
        bk, bg = -1, 0.0
        for k in range(a + 3, b - 2):
            gn = base - sse(a, k) - sse(k, b)
            if gn > bg:
                bg, bk = gn, k
        if bk > 0 and bg > pen:
            rec(a, bk)
            rec(bk, b)
        else:
            out.append((a, b))

    rec(0, m)
    out.sort()
    return out

def seginfo(bt, sm, bv, raw):
    segs = []
    for a, b in raw:
        segs.append([a, b, median(bv[a:b]), bt[a], bt[b - 1]])
    mg = [segs[0]]
    for s in segs[1:]:
        if abs(s[2] - mg[-1][2]) < 0.05:
            p = mg[-1]
            p[1] = s[1]
            p[3] = min(p[3], s[3])
            p[4] = max(p[4], s[4])
            p[2] = median(bv[p[0]:p[1]])
        else:
            mg.append(s)
    return mg

def cost_step(xs, ys, c):
    lo = [y for x, y in zip(xs, ys) if x < c]
    hi = [y for x, y in zip(xs, ys) if x >= c]
    if len(lo) < 2 or len(hi) < 2:
        return None
    m1, m2 = median(lo), median(hi)
    return sum(abs(y - m1) for y in lo) + sum(abs(y - m2) for y in hi)

def cost_rise(xs, ys, c):
    lo = [y for x, y in zip(xs, ys) if x < c]
    post = [(x, y) for x, y in zip(xs, ys) if x >= c]
    if len(lo) < 2 or len(post) < 3:
        return None
    m1 = median(lo)
    n = len(post)
    mx = sum(x for x, _ in post) / n
    my = sum(y for _, y in post) / n
    den = sum((x - mx) ** 2 for x, _ in post)
    sl = sum((x - mx) * (y - my) for x, y in post) / den if den else 0.0
    if sl < 0:
        return None
    ic = my - sl * mx
    return (sum(abs(y - m1) for y in lo)
            + sum(abs(y - (sl * x + ic)) for x, y in post))

def classify(t, v):
    n = len(t)
    lg = [math.log10(x) for x in v]
    act = fsplit(t, lg)
    keep = []
    for ii, i in enumerate(act):
        pre = [lg[j] for j in act[max(0, ii - 10):ii]]
        post = [lg[j] for j in act[ii + 1:ii + 11]]
        if pre and post and lg[i] < median(pre) - 0.45 and lg[i] < median(post) - 0.45:
            continue
        keep.append(i)
    if len(keep) >= 15:
        act = keep
    ta = [t[i] for i in act]
    va = [lg[i] for i in act]
    m = len(ta)
    if m < 15 or ta[-1] - ta[0] < 14:
        return "insufficient_data", None
    gl = [False] * m
    for i in range(1, m - 1):
        nb = median([va[i - 1], va[i + 1]])
        if abs(va[i] - nb) > 0.35 and abs(va[i - 1] - va[i + 1]) < 0.12:
            gl[i] = True
    bins = {}
    for tt, vv in zip(ta, va):
        bins.setdefault(int(tt // 1), []).append(vv)
    bt = sorted(bins)
    bv = [median(bins[b]) for b in bt]
    mb = len(bt)
    sm = []
    j0 = j1 = 0
    for i, b in enumerate(bt):
        while bt[j0] < b - 2:
            j0 += 1
        while j1 < mb and bt[j1] <= b + 2:
            j1 += 1
        sm.append(median(bv[j0:j1]))
    E = median(bv[-7:]) if mb >= 7 else median(bv)
    segs = seginfo(bt, sm, bv, segsplit(bt, sm))
    third = bt[0] + (bt[-1] - bt[0]) / 3.0
    cand = [s for s in segs if s[3] <= third]
    B0 = max(cand, key=lambda s: s[1] - s[0])[2] if cand else segs[0][2]

    def onset(day):
        j = 0
        while j < m and ta[j] < day:
            j += 1
        if j == 0:
            return ta[0]
        if j >= m:
            return ta[-1]
        return (ta[j - 1] + ta[j]) / 2.0

    def rule_c():
        thr = B0 + 0.079
        j = m - 1
        cnt = 0
        first = None
        while j >= 0 and va[j] > thr:
            if not gl[j]:
                cnt += 1
                first = j
            j -= 1
        if first is None or cnt < 2 or cnt > 5:
            return False
        prev = ta[j] if j >= 0 else ta[0]
        return (ta[-1] - (prev + ta[first]) / 2.0) < 7.0

    if E - B0 < 0.13:
        thr = B0 + 0.10
        elev = [bv[j] > thr for j in range(mb)]
        runs = []
        j = 0
        while j < mb:
            if elev[j]:
                k = j
                while k + 1 < mb and (elev[k + 1] or (k + 2 < mb and elev[k + 2])):
                    k += 1
                    if not elev[k] and k + 1 < mb and elev[k + 1]:
                        k += 1
                runs.append((j, k))
                j = k + 1
            else:
                j += 1
        for a, b in runs:
            rd = [i for i in range(m) if bt[a] <= ta[i] <= bt[b] + 1]
            span = (ta[rd[-1]] - ta[rd[0]]) if rd else 0.0
            peak = median(bv[a:b + 1])
            pre = [bv[j] for j in range(max(0, a - 7), a)]
            postb = [bv[j] for j in range(b + 1, min(mb, b + 8))]
            ok_pre = (not pre) or median(pre) < B0 + 0.13
            ok_post = bool(postb) and median(postb) < B0 + 0.13
            nbins = sum(1 for j in range(a, b + 1) if bv[j] > thr)
            if (len(rd) >= 4 and nbins >= 2 and span >= 2.0
                    and peak - B0 > 0.15 and ok_pre and ok_post):
                post = [k for k in range(m) if ta[k] >= bt[a]]
                if len(post) >= 7 and ta[-1] - ta[post[0]] >= 14:
                    return "spike_recovery", onset(bt[a])

    if len(segs) >= 3 and E - B0 < 0.13:
        for i in range(1, len(segs) - 1):
            lvl = segs[i][2]
            nb = max(segs[i - 1][2], segs[i + 1][2])
            dur = segs[i][4] - segs[i][3] + 1
            if lvl - nb > 0.15 and dur >= 2.0:
                post = [k for k in range(m) if ta[k] >= segs[i][3]]
                if len(post) >= 7 and ta[-1] - ta[post[0]] >= 14:
                    return "spike_recovery", onset(segs[i][3])

    if E - B0 > 0.06:
        t2 = None
        for j, b in enumerate(bt):
            fwd = sm[j:j + 5]
            if fwd and median(fwd) > B0 + 0.25:
                t2 = b
                break
        if t2 is None:
            t2 = bt[-1]
        plateau = None
        for s in segs:
            if s[4] - s[3] + 1 >= 10 and s[2] < min(B0 + 0.10, E - 0.06):
                plateau = s
        lo_w = plateau[3] if plateau is not None else bt[0]
        hi_w = min(bt[-1], t2 + 21)
        xs = [b for b in bt if lo_w <= b <= hi_w]
        ys = [bv[j] for j, b in enumerate(bt) if lo_w <= b <= hi_w]
        bs = (None, None)
        br = (None, None)
        for c in xs:
            cs = cost_step(xs, ys, c)
            if cs is not None and (bs[1] is None or cs < bs[1]):
                bs = (c, cs)
            cr = cost_rise(xs, ys, c)
            if cr is not None and (br[1] is None or cr < br[1]):
                br = (c, cr)
        if bs[0] is None and br[0] is None:
            return "no_change", None
        c_step = bs[0] if bs[0] is not None else br[0]
        c_early = br[0] if br[0] is not None else c_step
        pre = [y for x, y in zip(xs, ys) if x < c_step]
        postl = [y for x, y in zip(xs, ys) if x >= c_step]
        if not pre or not postl or median(postl) - median(pre) < 0.06:
            if rule_c():
                return "insufficient_data", None
            return "no_change", None
        pp = [(b, bv[j]) for j, b in enumerate(bt) if b >= c_early + 3]
        growth = 0.0
        if len(pp) >= 5:
            nn = len(pp)
            mx = sum(x for x, _ in pp) / nn
            my = sum(y for _, y in pp) / nn
            den = sum((x - mx) ** 2 for x, _ in pp)
            sl = sum((x - mx) * (y - my) for x, y in pp) / den if den else 0.0
            growth = sl * (pp[-1][0] - pp[0][0])
        if growth > 0.10:
            c, lab = c_early, "sustained_rise"
        else:
            c, lab = c_step, "step_stable"
        pk = sorted(sm)[int(0.90 * (len(sm) - 1))]
        if median(bv[-7:]) - B0 < 0.13 and pk - B0 > 0.18:
            lab = "spike_recovery"
        post = [k for k in range(m) if ta[k] >= c]
        if len(post) >= 7 and ta[-1] - ta[post[0]] >= 14:
            return lab, onset(c)
        if len(post) >= 2 and rule_c():
            return "insufficient_data", None
        if len(post) >= 6:
            return lab, onset(c)
        return "no_change", None

    if rule_c():
        return "insufficient_data", None
    return "no_change", None

def main():
    inp = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    outp = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(outp, exist_ok=True)
    for name in sorted(os.listdir(inp)):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(inp, name), "r", encoding="utf-8") as fh:
            d = json.loads(fh.read())
        lab, on = classify(d["timestamps"], d["values"])
        with open(os.path.join(outp, name[:-3] + ".out"), "w", encoding="utf-8") as fh:
            fh.write(json.dumps({"label": lab, "onset_time": on}) + "\n")

if __name__ == "__main__":
    main()
