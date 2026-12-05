"""Vibration trend classification and onset estimation.

Reads one UTF-8 JSON line per .in file in MAKEFUN_INPUT_DIR (default /input)
and writes one UTF-8 JSON line per matching .out file in MAKEFUN_OUTPUT_DIR
(default /output), same stem.  Output: {"label": ..., "onset_time": ...}.

Method (all in log10 space, values are positive amplitudes):
  1. Split off low inactive-floor readings: the first large log-gap above the
     bottom cluster.  Isolated low readings with active neighbours are kept
     as glitches (they count for the active timestamps, not for the level).
  2. Rules A/B: fewer than 15 active readings, or an active span under
     14 days, means insufficient_data, whatever the shape.
  3. Robust level from segment medians of the active readings; fit
     flat / step / rise / spike changepoint models on the segments and pick
     the change by effect size and variance explained.
  4. A change needs confirmation: at least 6 actives strictly before onset
     spanning at least 10 days, and at least 7 at/after onset spanning at
     least 14 days; otherwise insufficient_data (this is also rule C's
     tail-only departure).
  5. Onset: for a step/spike, where the smoothed level crosses the
     log-midpoint between the old and the new level (nearest the fitted
     changepoint, so an early transient cannot win); for a rise, the
     changepoint of the flat-then-rising fit in VALUE space, since the
     generator's rises are (near-)linear in value and the log-space fit
     is pulled early by the daily/weekly cycles.
"""

import json
import math
import os
import sys
from bisect import insort

DEBUG = os.environ.get("VIB_DEBUG") == "1"


def log(*a):
    if DEBUG:
        print(*a, file=sys.stderr)


def median(xs):
    xs = sorted(xs)
    n = len(xs)
    if n == 0:
        return 0.0
    m = n // 2
    return xs[m] if n % 2 else 0.5 * (xs[m - 1] + xs[m])


def rolling_median(vals, win):
    """Centered rolling median; win is odd.  O(n * win log win)."""
    n = len(vals)
    half = win // 2
    out = [0.0] * n
    for i in range(n):
        lo = max(0, i - half)
        hi = min(n, i + half + 1)
        out[i] = median(vals[lo:hi])
    return out


def wmean(pairs):
    s = sum(w for _, w in pairs)
    if s == 0:
        return 0.0
    return sum(v * w for v, w in pairs) / s


def sse_flat(ys, ws):
    m = wmean(list(zip(ys, ws)))
    return sum(w * (y - m) ** 2 for y, w in zip(ys, ws)), m


def fit_step(ts, ys, ws):
    """Best split: flat before, flat after.  Returns (sse, idx, a, b)."""
    k = len(ys)
    best = (float("inf"), 0, 0.0, 0.0)
    for s in range(2, k - 1):
        sa, a = sse_flat(ys[:s], ws[:s])
        sb, b = sse_flat(ys[s:], ws[s:])
        if sa + sb < best[0]:
            best = (sa + sb, s, a, b)
    return best


def fit_rise(ts, ys, ws):
    """Best split: flat before, linear (slope >= 0) after, anchored at the
    split time.  Returns (sse, idx, a, slope)."""
    k = len(ys)
    best = (float("inf"), 0, 0.0, 0.0)
    for s in range(2, k - 1):
        sa, a = sse_flat(ys[:s], ws[:s])
        # weighted LS of y = a + b*(t - ts) over post segments, b >= 0
        t0 = ts[s]
        num = 0.0
        den = 0.0
        for j in range(s, k):
            d = ts[j] - t0
            num += ws[j] * d * (ys[j] - a)
            den += ws[j] * d * d
        b = num / den if den > 0 else 0.0
        if b < 0:
            b = 0.0
        sb = 0.0
        for j in range(s, k):
            pred = a + b * (ts[j] - t0)
            sb += ws[j] * (ys[j] - pred) ** 2
        if sa + sb < best[0]:
            best = (sa + sb, s, a, b)
    return best


def fit_rise_value(ts, ys, ws):
    """Best split: flat before, linear (slope >= 0) after, in VALUE space.
    Returns (sse, idx, a, slope).  Used only for the rise onset, never for
    the change/no-change decision (its SSE is on a different scale)."""
    k = len(ys)
    best = (float("inf"), 0, 0.0, 0.0)
    for s in range(2, k - 1):
        sa, a = sse_flat(ys[:s], ws[:s])
        t0 = ts[s]
        num = 0.0
        den = 0.0
        for j in range(s, k):
            d = ts[j] - t0
            num += ws[j] * d * (ys[j] - a)
            den += ws[j] * d * d
        b = num / den if den > 0 else 0.0
        if b < 0:
            b = 0.0
        sb = 0.0
        for j in range(s, k):
            pred = a + b * (ts[j] - t0)
            sb += ws[j] * (ys[j] - pred) ** 2
        if sa + sb < best[0]:
            best = (sa + sb, s, a, b)
    return best


def fit_spike(ts, ys, ws):
    """Best (onset, end): flat outside, higher flat inside.
    Returns (sse, s, e, a, b)."""
    k = len(ys)
    best = (float("inf"), 0, 0, 0.0, 0.0)
    for s in range(1, k - 2):
        for e in range(s + 1, k):
            out_y = ys[:s] + ys[e:]
            out_w = ws[:s] + ws[e:]
            so, a = sse_flat(out_y, out_w)
            si, b = sse_flat(ys[s:e], ws[s:e])
            if so + si < best[0]:
                best = (so + si, s, e, a, b)
    return best


def solve(t, v):
    n = len(t)
    if n < 4:
        return "insufficient_data", None
    lg = [math.log10(x) if x > 0 else -9.0 for x in v]

    # ---- 1. floor split: first large log-gap above the bottom cluster ----
    order = sorted(range(n), key=lambda i: lg[i])
    sl = [lg[i] for i in order]
    thresh = None
    for k in range(3, n):
        # a floor is a minority of the readings: if the low cluster is
        # already half the series it is the baseline (e.g. of a spike),
        # not an inactive floor
        if k > 0.5 * n:
            break
        if sl[k] - sl[k - 1] >= 0.18:
            lo, hi = sl[:k], sl[k:]
            if median(hi) - median(lo) >= 0.45:
                # time guard: a low cluster sitting entirely BEFORE the
                # high cluster is an early level (a step or a rise), not
                # an inactive floor.  A real floor is interleaved with
                # the active readings (or comes after them), so at least
                # a few low readings must occur after the first high one.
                lo_idx = [order[j] for j in range(k)]
                t_hi_min = min(t[order[j]] for j in range(k, n))
                n_lo_after = sum(1 for i in lo_idx if t[i] > t_hi_min)
                if n_lo_after >= max(1, 0.05 * len(lo_idx)):
                    thresh = 0.5 * (sl[k - 1] + sl[k])
                break
    # state: 0 floor, 1 active, 2 glitch (counts as active, not for level)
    state = [1] * n
    if thresh is not None:
        state = [1 if x >= thresh else 0 for x in lg]
        for i in range(n):
            if state[i] == 0:
                # a glitch is an isolated low reading: both immediate
                # neighbours are active and it sits far (>= 1 dex) below
                # the local active level; a floor stretch is not a glitch
                if (0 < i < n - 1 and state[i - 1] == 1
                        and state[i + 1] == 1):
                    near = [lg[j] for j in
                            range(max(0, i - 5), min(n, i + 6))
                            if state[j] == 1]
                    if near and median(near) - lg[i] >= 1.0:
                        state[i] = 2
    log("floor_thresh", thresh, "n_floor", state.count(0),
        "n_glitch", state.count(2))

    # ---- 2. rules A / B ----
    act_idx = [i for i in range(n) if state[i] in (1, 2)]
    n_act = len(act_idx)
    if n_act < 15:
        return "insufficient_data", None
    t_first, t_last = t[act_idx[0]], t[act_idx[-1]]
    if t_last - t_first < 14.0:
        return "insufficient_data", None

    # level series: state-1 readings only
    lt = [t[i] for i in range(n) if state[i] == 1]
    ll = [lg[i] for i in range(n) if state[i] == 1]
    lv = [v[i] for i in range(n) if state[i] == 1]
    if len(lt) < 8:
        return "insufficient_data", None

    # smoothed level (rolling median over active readings)
    sm = rolling_median(ll, 9 if len(ll) >= 9 else (len(ll) | 1))

    # ---- 3. segments (equal-count) ----
    kseg = max(4, min(24, len(lt) // 3))
    seg_t, seg_y, seg_v, seg_w = [], [], [], []
    base = len(lt) // kseg
    rem = len(lt) % kseg
    pos = 0
    for s in range(kseg):
        cnt = base + (1 if s < rem else 0)
        seg_t.append(median(lt[pos:pos + cnt]))
        seg_y.append(median(ll[pos:pos + cnt]))
        seg_v.append(median(lv[pos:pos + cnt]))
        seg_w.append(cnt)
        pos += cnt
    kseg = len(seg_t)
    q = max(1, kseg // 4)
    early = median(seg_y[:q])
    late = median(seg_y[-q:])
    peak = max(seg_y)
    pidx = seg_y.index(peak)
    log("segments", [(round(x, 1), round(y, 3)) for x, y in zip(seg_t, seg_y)])
    log("early", round(early, 3), "late", round(late, 3),
        "peak", round(peak, 3), "pidx", pidx)

    # noise scale from residuals against the smoothed level
    res = [a - b for a, b in zip(ll, sm)]
    med_r = median(res)
    sigma = 1.4826 * median([abs(r - med_r) for r in res])
    log("sigma", round(sigma, 4))

    sse0, _ = sse_flat(seg_y, seg_w)
    s_step, s_idx, a_step, b_step = fit_step(seg_t, seg_y, seg_w)
    s_rise, r_idx, a_rise, b_rise = fit_rise(seg_t, seg_y, seg_w)
    s_spike, sp_s, sp_e, a_spike, b_spike = fit_spike(seg_t, seg_y, seg_w)
    # value-space rise fit: only its changepoint is used (rise onset)
    _, rv_idx, _, _ = fit_rise_value(seg_t, seg_v, seg_w)
    log("sse0", round(sse0, 4), "step", round(s_step, 4), s_idx,
        "rise", round(s_rise, 4), r_idx,
        "spike", round(s_spike, 4), sp_s, sp_e)

    rise_late = late - early
    spike_excess = peak - max(early, late)
    changed = min(s_step, s_rise, s_spike) < 0.6 * sse0 if sse0 > 0 else False
    log("rise_late", round(rise_late, 3), "spike_excess",
        round(spike_excess, 3), "changed", changed)

    label = None
    onset = None
    kind = None  # 'step' | 'rise' | 'spike'

    # ---- spike: middle peak, ends back near the early level ----
    # a spike may recover only most of the way (late level a little
    # above early), so the gates use 0.18 dex, not 0.10
    if (spike_excess > 0.12 and rise_late < 0.18 and (peak - late) > 0.12
            and changed and s_spike <= min(s_step, s_rise) * 1.15):
        # recovery: segments after the peak return near early
        after = seg_y[sp_e:] if sp_e < kseg else []
        rec = median(after) if after else 99.0
        # elevated period: multi-day, multi-reading
        elev = [i for i in range(n)
                if state[i] == 1 and seg_t[sp_s] <= t[i] <= seg_t[min(sp_e, kseg - 1)]]
        span_elev = (max(t[i] for i in elev) - min(t[i] for i in elev)) if elev else 0.0
        log("spike check rec", round(rec - early, 3),
            "n_elev", len(elev), "span_elev", round(span_elev, 1))
        if rec - early < 0.18 and len(elev) >= 3 and span_elev >= 2.0:
            label, kind = "spike_recovery", "spike"

    # ---- rise or step ----
    if label is None and rise_late > 0.05 and changed:
        # fraction of the total rise happening in the last half of the
        # post-onset period: ~0 for a step, large for a sustained rise
        c = seg_t[s_idx] if s_step <= s_rise else seg_t[r_idx]
        post = [j for j in range(kseg) if seg_t[j] >= c]
        if len(post) >= 4:
            mid = post[len(post) // 2]
            # level AT the midpoint of the post period (not the median
            # of everything after it, which underestimates a rise)
            lvl_mid = median(seg_y[max(0, mid - 1):mid + 2])
            lvl_end = median(seg_y[-max(1, len(post) // 4):])
            frac = (lvl_end - lvl_mid) / rise_late if rise_late > 0 else 0.0
        else:
            frac = 0.0
        log("rise/step frac", round(frac, 3), "onset_seg_t", round(c, 2))
        kind = "rise" if frac > 0.15 else "step"
        label = "sustained_rise" if kind == "rise" else "step_stable"

    if label is None:
        return "no_change", None

    # ---- 4. onset ----
    if kind == "rise":
        # changepoint of the flat-then-rising fit in VALUE space
        onset = seg_t[rv_idx]
    else:
        # crossing of the log-midpoint between old and new level;
        # anchor on the fitted changepoint and take the crossing
        # nearest to it, so an early transient crossing cannot win
        lo_lvl = early
        hi_lvl = peak if kind == "spike" else late
        mid_lvl = 0.5 * (lo_lvl + hi_lvl)
        anchor = seg_t[sp_s] if kind == "spike" else seg_t[s_idx]
        onset = None
        best_d = float("inf")
        for j in range(1, len(lt)):
            if sm[j - 1] < mid_lvl <= sm[j]:
                f = (mid_lvl - sm[j - 1]) / (sm[j] - sm[j - 1]) \
                    if sm[j] != sm[j - 1] else 0.0
                cand = lt[j - 1] + f * (lt[j] - lt[j - 1])
                if abs(cand - anchor) < best_d:
                    best_d, onset = abs(cand - anchor), cand
        if onset is None:
            onset = anchor
    log("onset", onset, "kind", kind)

    # ---- 5. confirmation: enough actives before and after onset ----
    pre = [i for i in act_idx if t[i] < onset]
    post = [i for i in act_idx if t[i] >= onset]
    pre_span = (t[pre[-1]] - t[pre[0]]) if len(pre) >= 2 else 0.0
    post_span = (t[post[-1]] - t[post[0]]) if len(post) >= 2 else 0.0
    log("confirm pre", len(pre), round(pre_span, 1),
        "post", len(post), round(post_span, 1))
    if len(pre) < 6 or pre_span < 10.0:
        return "insufficient_data", None
    if len(post) < 7 or post_span < 14.0:
        return "insufficient_data", None
    # a spike must show elevation and recovery inside the post group
    if kind == "spike":
        post_lvls = [lg[i] for i in post if state[i] == 1]
        if post_lvls and max(post_lvls) - early < 0.12:
            return "insufficient_data", None

    onset = min(max(onset, t[0]), t[-1])
    return label, onset


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        stem = name[:-3]
        with open(os.path.join(in_dir, name), "r", encoding="utf-8") as f:
            data = json.loads(f.read())
        label, onset = solve(data["timestamps"], data["values"])
        out = {"label": label, "onset_time": onset}
        with open(os.path.join(out_dir, stem + ".out"), "w",
                  encoding="utf-8") as f:
            f.write(json.dumps(out) + "\n")


if __name__ == "__main__":
    main()
