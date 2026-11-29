"""Vibration trend classification and onset estimation.

Reads one JSON line per case (timestamps and values), infers the trend label
(sustained_rise, step_stable, spike_recovery, no_change, insufficient_data)
and the onset time, and writes one JSON line per case.
"""

import bisect
import json
import math
import os
from statistics import median

# Thresholds in log10 amplitude space.
MIN_SPLIT_GAP = 0.15
STRONG_SPLIT_GAP = 0.45
BIG_SPLIT_GAP = 0.7
MEDIAN_DROP = 0.5
MEDIAN_DROP_BIG = 0.7
DIP_MARGIN = 0.45
GLITCH_DEV = 0.35
GLITCH_FLAT = 0.12
MERGE_TOL = 0.05
BASE_TOL = 0.13
RISE_TOL = 0.06
SPIKE_TOL = 0.15
STEP_TOL = 0.1
TAIL_ELEVATED = 0.079
# Counts and spans from the brief.
MIN_READINGS = 15
MIN_SPAN = 14
MIN_POST_ONSET = 7
MIN_POST_SPAN = 14
MIN_POST_FALLBACK = 6


def find_active(times, log_values):
    """Split off the low inactive floor; return indices of active readings."""
    n = len(times)
    ordered = sorted(log_values)
    gaps = sorted(
        ((ordered[i + 1] - ordered[i], ordered[i + 1], i + 1, n - i - 1)
         for i in range(n - 1)),
        reverse=True,
    )
    first = True
    for gap, cutoff, n_below, n_above in gaps:
        if gap <= MIN_SPLIT_GAP:
            break
        if (n_above < 5 and not (n_above >= 3 and gap > BIG_SPLIT_GAP)) \
                or n_below < 2:
            continue
        below = [i for i in range(n) if log_values[i] < cutoff]
        above = [i for i in range(n) if log_values[i] >= cutoff]
        flags = [0 if log_values[i] < cutoff else 1 for i in range(n)]
        transitions = sum(1 for a, b in zip(flags, flags[1:]) if a != b)
        low_med = median([log_values[i] for i in below])
        high_med = median([log_values[i] for i in above])
        high_span = times[above[-1]] - times[above[0]]
        high_to_end = above[-1] == n - 1
        ok = gap > STRONG_SPLIT_GAP and (
            transitions >= 4
            or (high_span < MIN_SPAN and high_to_end)
            or low_med < high_med - MEDIAN_DROP_BIG
        )
        if not ok and first and gap > MIN_SPLIT_GAP and transitions >= 4 \
                and low_med < high_med - MEDIAN_DROP:
            low_times = sorted(times[i] for i in below)
            near = 0
            for i in above:
                k = bisect.bisect_left(low_times, times[i] - 2)
                if k < len(low_times) and low_times[k] <= times[i] + 2:
                    near += 1
            ok = near >= 0.5 * len(above)
        first = False
        if ok:
            return above
    return list(range(n))


def segment(days, smoothed):
    """Binary segmentation of the smoothed series into constant pieces."""
    m = len(smoothed)
    if m < 6:
        return [(0, m)]
    diffs = [abs(smoothed[i + 1] - smoothed[i]) for i in range(m - 1)]
    sigma = max(1.4826 * median(diffs) / 1.4142, 0.015)
    penalty = 3 * sigma * sigma * math.log(m)
    prefix = [0.0]
    prefix_sq = [0.0]
    for y in smoothed:
        prefix.append(prefix[-1] + y)
        prefix_sq.append(prefix_sq[-1] + y * y)

    def sse(a, b):
        n = b - a
        s = prefix[b] - prefix[a]
        return prefix_sq[b] - prefix_sq[a] - s * s / n

    out = []

    def split(a, b):
        if b - a < 6:
            out.append((a, b))
            return
        base = sse(a, b)
        best_k, best_gain = -1, 0.0
        for k in range(a + 3, b - 2):
            gain = base - sse(a, k) - sse(k, b)
            if gain > best_gain:
                best_gain, best_k = gain, k
        if best_k > 0 and best_gain > penalty:
            split(a, best_k)
            split(best_k, b)
        else:
            out.append((a, b))

    split(0, m)
    out.sort()
    return out


def merge_segments(days, bucket_values, raw):
    """Turn raw segments into [start, end, median, start_day, end_day] rows."""
    segs = []
    for a, b in raw:
        segs.append([a, b, median(bucket_values[a:b]), days[a], days[b - 1]])
    merged = [segs[0]]
    for seg in segs[1:]:
        if abs(seg[2] - merged[-1][2]) < MERGE_TOL:
            prev = merged[-1]
            prev[1] = seg[1]
            prev[3] = min(prev[3], seg[3])
            prev[4] = max(prev[4], seg[4])
            prev[2] = median(bucket_values[prev[0]:prev[1]])
        else:
            merged.append(seg)
    return merged


def step_cost(xs, ys, cut):
    """L1 cost of a step (two medians) split at cut; None if too few points."""
    lo = [y for x, y in zip(xs, ys) if x < cut]
    hi = [y for x, y in zip(xs, ys) if x >= cut]
    if len(lo) < 2 or len(hi) < 2:
        return None
    m1, m2 = median(lo), median(hi)
    return sum(abs(y - m1) for y in lo) + sum(abs(y - m2) for y in hi)


def ramp_cost(xs, ys, cut):
    """L1 cost of a flat-then-rising fit split at cut; None if unusable."""
    lo = [y for x, y in zip(xs, ys) if x < cut]
    post = [(x, y) for x, y in zip(xs, ys) if x >= cut]
    if len(lo) < 2 or len(post) < 3:
        return None
    m1 = median(lo)
    n = len(post)
    mx = sum(x for x, _ in post) / n
    my = sum(y for _, y in post) / n
    dn = sum((x - mx) ** 2 for x, _ in post)
    slope = sum((x - mx) * (y - my) for x, y in post) / dn if dn else 0.0
    if slope < 0:
        return None
    intercept = my - slope * mx
    return sum(abs(y - m1) for y in lo) + sum(
        abs(y - (slope * x + intercept)) for x, y in post
    )


def classify(times, values):
    """Return (label, onset_time) for one series."""
    n = len(times)
    log_values = [math.log10(x) for x in values]
    active = find_active(times, log_values)
    kept = []
    for pos, idx in enumerate(active):
        prev = [log_values[j] for j in active[max(0, pos - 10):pos]]
        nxt = [log_values[j] for j in active[pos + 1:pos + 11]]
        if not prev or not nxt:
            kept.append(idx)
            continue
        prev_med = median(prev)
        next_med = median(nxt)
        if log_values[idx] < prev_med - DIP_MARGIN \
                and log_values[idx] < next_med - DIP_MARGIN:
            continue
        kept.append(idx)
    if len(kept) >= MIN_READINGS:
        active = kept
    T = [times[i] for i in active]
    V = [log_values[i] for i in active]
    m = len(T)
    if m < MIN_READINGS or T[-1] - T[0] < MIN_SPAN:
        return "insufficient_data", None
    glitch = [0] * m
    for i in range(1, m - 1):
        neighbour = median([V[i - 1], V[i + 1]])
        if abs(V[i] - neighbour) > GLITCH_DEV \
                and abs(V[i - 1] - V[i + 1]) < GLITCH_FLAT:
            glitch[i] = 1
    buckets = {}
    for tt, vv in zip(T, V):
        buckets.setdefault(int(tt // 1), []).append(vv)
    days = sorted(buckets)
    bucket_values = [median(buckets[d]) for d in days]
    n_days = len(days)
    smoothed = []
    j0 = j1 = 0
    for i, day in enumerate(days):
        while days[j0] < day - 2:
            j0 += 1
        while j1 < n_days and days[j1] <= day + 2:
            j1 += 1
        smoothed.append(median(bucket_values[j0:j1]))
    end_level = median(bucket_values[-7:]) if n_days >= 7 else median(bucket_values)
    segments = merge_segments(days, bucket_values, segment(days, smoothed))
    third = days[0] + (days[-1] - days[0]) / 3
    early = [s for s in segments if s[3] <= third]
    baseline = max(early, key=lambda s: s[1] - s[0])[2] if early \
        else segments[0][2]

    def onset_at(day):
        j = 0
        while j < m and T[j] < day:
            j += 1
        if j == 0:
            return T[0]
        if j >= m:
            return T[-1]
        return (T[j - 1] + T[j]) / 2

    def tail_is_short():
        """Rule C: a clear departure only at the very end, 2-5 readings."""
        thresh = baseline + TAIL_ELEVATED
        j = m - 1
        count = 0
        first_idx = None
        while j >= 0 and V[j] > thresh:
            if not glitch[j]:
                count += 1
                first_idx = j
            j -= 1
        if first_idx is None or count < 2 or count > 5:
            return False
        prev_time = T[j] if j >= 0 else T[0]
        return (T[-1] - (prev_time + T[first_idx]) / 2) < 7

    if end_level - baseline < BASE_TOL:
        thresh = baseline + STEP_TOL
        elevated = [bucket_values[j] > thresh for j in range(n_days)]
        runs = []
        j = 0
        while j < n_days:
            if elevated[j]:
                k = j
                while k + 1 < n_days and (elevated[k + 1]
                                          or (k + 2 < n_days and elevated[k + 2])):
                    k += 1
                    if not elevated[k] and k + 1 < n_days and elevated[k + 1]:
                        k += 1
                runs.append((j, k))
                j = k + 1
            else:
                j += 1
        for a, b in runs:
            in_run = [i for i in range(m) if days[a] <= T[i] <= days[b] + 1]
            span = (T[in_run[-1]] - T[in_run[0]]) if in_run else 0.0
            peak = median(bucket_values[a:b + 1])
            before = [bucket_values[j] for j in range(max(0, a - 7), a)]
            after = [bucket_values[j] for j in range(b + 1, min(n_days, b + 8))]
            low_before = (not before) or median(before) < baseline + BASE_TOL
            low_after = bool(after) and median(after) < baseline + BASE_TOL
            n_high = sum(1 for j in range(a, b + 1) if bucket_values[j] > thresh)
            if len(in_run) >= 4 and n_high >= 2 and span >= 2 \
                    and peak - baseline > SPIKE_TOL and low_before and low_after:
                post = [k for k in range(m) if T[k] >= days[a]]
                if len(post) >= MIN_POST_ONSET \
                        and T[-1] - T[post[0]] >= MIN_POST_SPAN:
                    return "spike_recovery", onset_at(days[a])
    if len(segments) >= 3 and end_level - baseline < BASE_TOL:
        for i in range(1, len(segments) - 1):
            level = segments[i][2]
            neighbours = max(segments[i - 1][2], segments[i + 1][2])
            duration = segments[i][4] - segments[i][3] + 1
            if level - neighbours > SPIKE_TOL and duration >= 2:
                post = [k for k in range(m) if T[k] >= segments[i][3]]
                if len(post) >= MIN_POST_ONSET \
                        and T[-1] - T[post[0]] >= MIN_POST_SPAN:
                    return "spike_recovery", onset_at(segments[i][3])
    if end_level - baseline > RISE_TOL:
        first_rise = None
        for j, day in enumerate(days):
            window = smoothed[j:j + 5]
            if window and median(window) > baseline + 0.25:
                first_rise = day
                break
        if first_rise is None:
            first_rise = days[-1]
        plateau = None
        for seg in segments:
            if seg[4] - seg[3] + 1 >= 10 \
                    and seg[2] < min(baseline + STEP_TOL, end_level - RISE_TOL):
                plateau = seg
        low_day = plateau[3] if plateau is not None else days[0]
        high_day = min(days[-1], first_rise + 21)
        xs = [d for d in days if low_day <= d <= high_day]
        ys = [bucket_values[j] for j, d in enumerate(days)
              if low_day <= d <= high_day]
        best_step = (None, None)
        best_ramp = (None, None)
        for c in xs:
            cs = step_cost(xs, ys, c)
            if cs is not None and (best_step[1] is None or cs < best_step[1]):
                best_step = (c, cs)
            cr = ramp_cost(xs, ys, c)
            if cr is not None and (best_ramp[1] is None or cr < best_ramp[1]):
                best_ramp = (c, cr)
        if best_step[0] is None and best_ramp[0] is None:
            return "no_change", None
        step_day = best_step[0] if best_step[0] is not None else best_ramp[0]
        ramp_day = best_ramp[0] if best_ramp[0] is not None else step_day
        pre = [y for x, y in zip(xs, ys) if x < step_day]
        post_ys = [y for x, y in zip(xs, ys) if x >= step_day]
        if not pre or not post_ys or median(post_ys) - median(pre) < RISE_TOL:
            if tail_is_short():
                return "insufficient_data", None
            return "no_change", None
        tail = [(d, bucket_values[j]) for j, d in enumerate(days)
                if d >= ramp_day + 3]
        growth = 0.0
        if len(tail) >= 5:
            nn = len(tail)
            mx = sum(x for x, _ in tail) / nn
            my = sum(y for _, y in tail) / nn
            dn = sum((x - mx) ** 2 for x, _ in tail)
            slope = sum((x - mx) * (y - my) for x, y in tail) / dn if dn else 0.0
            growth = slope * (tail[-1][0] - tail[0][0])
        if growth > STEP_TOL:
            change_day, label = ramp_day, "sustained_rise"
        else:
            change_day, label = step_day, "step_stable"
        peak_smooth = sorted(smoothed)[int(0.9 * (len(smoothed) - 1))]
        if median(bucket_values[-7:]) - baseline < BASE_TOL \
                and peak_smooth - baseline > 0.18:
            label = "spike_recovery"
        post = [k for k in range(m) if T[k] >= change_day]
        if len(post) >= MIN_POST_ONSET and T[-1] - T[post[0]] >= MIN_POST_SPAN:
            return label, onset_at(change_day)
        if len(post) >= 2 and tail_is_short():
            return "insufficient_data", None
        if len(post) >= MIN_POST_FALLBACK:
            return label, onset_at(change_day)
        return "no_change", None
    if tail_is_short():
        return "insufficient_data", None
    return "no_change", None


def main():
    inp = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out, exist_ok=True)
    for name in sorted(os.listdir(inp)):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(inp, name), "r", encoding="utf-8") as fh:
            d = json.loads(fh.read())
        lab, on = classify(d["timestamps"], d["values"])
        with open(os.path.join(out, name[:-3] + ".out"), "w",
                  encoding="utf-8") as fh:
            fh.write(json.dumps({"label": lab, "onset_time": on}) + "\n")


if __name__ == "__main__":
    main()
