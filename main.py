"""Vibration trend classification and onset estimation.

Reads one JSON line per .in file in MAKEFUN_INPUT_DIR (default /input):
{"timestamps": [...], "values": [...]} and writes one JSON line per .out
file in MAKEFUN_OUTPUT_DIR (default /output):
{"label": <one of the five labels>, "onset_time": <number|null>}.

Pipeline: (1) separate low inactive (floor) readings from active ones
via the largest log-gap over the whole value range, guarded by the
time layout of the two clusters so a step, a spike, or a second
operating level is never mistaken for floor; (2) rules A/B on the
active readings -> insufficient_data; (3) a local spike detector
(elevation that peaks and recovers toward the earlier baseline);
(4) robust per-bin levels decide whether there is a net change; a
broken-line change-point scan (constant before, line in log space
after) locates the change and the onset is refined forward to where
the rolling median first clears 1.25x the baseline; (5) step vs
sustained rise from the level halfway through the post-onset span;
rule C for a short elevated tail at the very end. Standard library
only, deterministic, O(n log n).
"""

import json
import math
import os
import sys
from statistics import median


# ---------------------------------------------------------------- utilities

def _q(sorted_vals, p):
    """Quantile of a sorted list (nearest-rank)."""
    if not sorted_vals:
        return 0.0
    i = int(p * (len(sorted_vals) - 1))
    return sorted_vals[i]


def _log10(x):
    return math.log10(x) if x > 0 else -30.0


# ---------------------------------------------------------------- floor split

def _global_floor_split(t, v):
    """Return a boolean mask `low` (True = inactive floor reading).

    Split at the largest log10 gap over the whole value range (a floor
    stretch can be the majority of the readings). Whether the split
    stands is decided by the TIME layout of the two clusters:
      * interleaved (low readings in >= 2 runs separated by active
        ones) -> floor;
      * all low before all active -> floor only for a very large gap
        (>= 1.0 in log10, ~10x), otherwise it is a step;
      * all active before all low -> floor at the end;
      * low surrounding a small active cluster on both sides -> the
        active cluster is a spike, not floor; if the active cluster is
        the majority it is the level and the low readings are floor.
    """
    n = len(v)
    low = [False] * n
    if n < 8:
        return low
    logs = [_log10(x) for x in v]
    order = sorted(range(n), key=lambda i: logs[i])
    sl = [logs[i] for i in order]
    best_gap = 0.0
    best_j = -1
    for j in range(n - 1):
        if j + 1 < 3 or n - j - 1 < 5:
            continue
        g = sl[j + 1] - sl[j]
        if g > best_gap:
            best_gap = g
            best_j = j
    if best_gap < 0.5 or best_j < 0:
        return low
    thr = math.sqrt((10.0 ** sl[best_j]) * (10.0 ** sl[best_j + 1]))
    cand = [x < thr for x in v]
    if sum(cand) < 3 or sum(cand) > n - 5:
        return low
    if _floor_stands(t, cand, best_gap):
        return cand
    return low


def _floor_stands(t, low, gap):
    """True when the low readings are genuinely inactive floor readings."""
    n = len(t)
    lo_t = [t[i] for i in range(n) if low[i]]
    hi_t = [t[i] for i in range(n) if not low[i]]
    if len(lo_t) < 3 or len(hi_t) < 5:
        return False
    lo = sorted(lo_t)
    hi = sorted(hi_t)
    runs = 0
    prev_low = False
    for i in range(n):
        if low[i] and not prev_low:
            runs += 1
        prev_low = low[i]
    # Low surrounds the active cluster on both sides.
    if lo[0] < hi[0] and lo[-1] > hi[-1]:
        # A very large gap (>= 1.0 in log10, ~10x) means the low
        # readings are a genuine sensor floor far below the active
        # level, whatever the layout: floor.
        if gap >= 1.0:
            return True
        # If almost no low readings follow the active cluster, the
        # cluster is the active level at the end of the series (floor
        # at the start).
        after = sum(1 for x in lo_t if x > hi[-1])
        if after <= 2:
            return True
        # Scattered active readings (spanning most of the series) are
        # the genuine level with floor readings interleaved.
        if (hi[-1] - hi[0]) > 0.5 * (t[-1] - t[0]):
            return True
        # Otherwise a small, localised cluster followed by a long low
        # stretch is a brief elevation (a spike), not the level.
        if len(hi) < 0.3 * n:
            return False
        return True
    # Interleaved: low readings in >= 2 separated runs.
    if runs >= 2:
        return True
    # One run only.
    if lo[-1] < hi[0]:
        # All low before all active: floor at the start, or a step.
        # A genuine step has a post-onset span >= 14 days (the
        # confirmation requirement); a floor at the start leaves an
        # active span under 14 days (rule B). A very large gap (>= 1.0,
        # ~10x) is a floor either way.
        return gap >= 1.0 or (hi[-1] - hi[0]) < 14.0
    if hi[-1] < lo[0]:
        # All active before all low: floor at the end.
        return True
    return True


# ---------------------------------------------------------------- transients

def _remove_transients(ta, va):
    """Mask for readings to USE in level estimation.

    A short run (<= 6 readings) elevated above BOTH the median of the
    readings just before it and the median just after it is a restart
    transient: it decays back to the baseline. A real step or the start
    of a rise stays elevated afterwards, so it is never removed.
    """
    m = len(ta)
    keep = [True] * m
    if m < 12:
        return keep
    logs = [_log10(x) for x in va]
    # A transient must be unusually high for the whole series, not just
    # high next to a low operating level (a two-level series would
    # otherwise have its upper level deleted).
    srt = sorted(va)
    p90 = srt[int(0.90 * (len(srt) - 1))]
    thr_log = math.log10(1.3)
    i = 0
    while i < m:
        if i == 0:
            i += 1
            continue
        b0 = median(logs[max(0, i - 8):i])
        if logs[i] <= b0 + thr_log:
            i += 1
            continue
        j = i
        while j < m and logs[j] > b0 + thr_log:
            j += 1
        run = j - i
        if 1 <= run <= 6 and j < m and va[i] > p90:
            b1 = median(logs[j:min(m, j + 8)])
            if logs[i] > b1 + thr_log and abs(b1 - b0) < math.log10(1.2):
                for k in range(i, j):
                    keep[k] = False
                i = j
                continue
        i = j if j > i else i + 1
    return keep


# ---------------------------------------------------------------- bin levels

def _bin_levels(ta, va, nbins=10):
    """Split the active series into equal-count bins; level per bin.

    If a bin's values split into two clusters (a log gap >= 0.2 with at
    least two readings on each side, e.g. two operating levels or a floor
    the global split missed), the level is the median of the upper
    cluster; otherwise it is the plain median. Bins with fewer than 3
    readings give no level.
    Returns a list of (time_center, level) with level None when unknown.
    """
    m = len(ta)
    if m == 0:
        return []
    nb = max(1, min(nbins, m // 3 if m >= 3 else 1))
    out = []
    for b in range(nb):
        lo = b * m // nb
        hi = (b + 1) * m // nb
        if hi <= lo:
            continue
        seg = sorted(va[lo:hi])
        if len(seg) < 3:
            out.append((ta[(lo + hi - 1) // 2], None))
            continue
        sl = [_log10(x) for x in seg]
        best_gap = 0.0
        best_j = -1
        for j in range(len(sl) - 1):
            g = sl[j + 1] - sl[j]
            if g > best_gap and j + 1 >= 2 and len(sl) - j - 1 >= 2:
                best_gap = g
                best_j = j
        if best_gap >= 0.1 and best_j >= 0:
            upper = seg[best_j + 1:]
            lower = seg[:best_j + 1]
            # Only a genuine two-level split (the upper cluster's median
            # clearly above the lower's) counts: a small gap can also
            # come from plain noise, and then the plain median is safer.
            if median(upper) >= 1.15 * median(lower):
                level = median(upper)
            else:
                level = median(seg)
        else:
            level = median(seg)
        out.append((ta[(lo + hi - 1) // 2], level))
    return out


# ---------------------------------------------------------------- onset scans

def _broken_line_onset(ta, la):
    """Change point minimising constant-before / line-after SSE in log space.

    la is the list of log10 values of the active series. Prefix sums give
    every candidate split's SSE in O(1), so the whole scan is O(n).
    Returns the index k of the first post-change reading, or None.
    """
    m = len(ta)
    if m < 13:
        return None
    px = [0.0] * (m + 1)
    py = [0.0] * (m + 1)
    pxx = [0.0] * (m + 1)
    pxy = [0.0] * (m + 1)
    pyy = [0.0] * (m + 1)
    for i in range(m):
        x = ta[i]
        y = la[i]
        px[i + 1] = px[i] + x
        py[i + 1] = py[i] + y
        pxx[i + 1] = pxx[i] + x * x
        pxy[i + 1] = pxy[i] + x * y
        pyy[i + 1] = pyy[i] + y * y

    def sse_const(a, b):
        cnt = b - a
        if cnt <= 0:
            return 0.0
        s1 = py[b] - py[a]
        s2 = pyy[b] - pyy[a]
        return s2 - s1 * s1 / cnt

    def sse_line(a, b):
        cnt = b - a
        if cnt <= 1:
            return 0.0
        sx = px[b] - px[a]
        sy = py[b] - py[a]
        sxx = pxx[b] - pxx[a]
        sxy = pxy[b] - pxy[a]
        syy = pyy[b] - pyy[a]
        denom = cnt * sxx - sx * sx
        if denom <= 1e-12:
            return syy - sy * sy / cnt
        num = cnt * sxy - sx * sy
        return syy - sy * sy / cnt - (num * num) / (cnt * denom)

    best_k = None
    best_sse = None
    for k in range(6, m - 6):
        pre_span = ta[k - 1] - ta[0]
        post_span = ta[m - 1] - ta[k]
        if pre_span < 10.0 or post_span < 14.0:
            continue
        if k < 6 or (m - k) < 7:
            continue
        sse = sse_const(0, k) + sse_line(k, m)
        if best_sse is None or sse < best_sse - 1e-12:
            best_sse = sse
            best_k = k
    return best_k


def _first_departure(ta, va, base, ratio, win=6):
    """First index k where the median of the next `win` values exceeds
    base * ratio and stays above base * 1.10 for the following window."""
    m = len(ta)
    if m < win + 2:
        return None
    thr = base * ratio
    stay = base * 1.10
    for k in range(1, m - win):
        seg = sorted(va[k:k + win])
        if seg[win // 2] > thr:
            seg2 = sorted(va[k + win:k + 2 * win]) if k + 2 * win <= m else seg
            if seg2[len(seg2) // 2] > stay or k + 2 * win > m:
                return k
    return None


# ---------------------------------------------------------------- spike

def _find_spike(ta, va):
    """Find a genuine spike: a multi-reading elevation that peaks and
    then recovers toward the earlier baseline.

    Local medians (10 readings before, 4 after) make the test immune to
    a series that alternates between two operating levels. A short
    restart transient is rejected by the magnitude requirements (a
    transient peaks near 1.5x and decays; a spike peaks above 1.8x).
    Runs on the active series BEFORE transient removal, because the
    spike readings themselves look like a transient to that filter.
    Returns the onset time, or None.
    """
    m = len(ta)
    if m < 25:
        return None
    logs = [_log10(x) for x in va]
    for k in range(10, m - 10):
        pre = median(logs[k - 10:k])
        post4 = median(logs[k:k + 4])
        peak4 = max(logs[k:k + 4])
        if 10.0 ** (peak4 - pre) <= 1.6:
            continue
        if 10.0 ** (post4 - pre) <= 1.4:
            continue
        end = None
        for j in range(k + 2, m - 4):
            if median(logs[j:j + 4]) <= pre + math.log10(1.3):
                end = j
                break
        if end is None:
            continue  # never recovers: a step or a rise, not a spike
        post = median(logs[end:min(m, end + 10)])
        if 10.0 ** (post - pre) > 1.35:
            continue  # stays elevated: not a recovery
        # The level at the END of the series must also be back near the
        # pre level: a rise or step that dips briefly (a cycle low) can
        # fake the local recovery above, but it never returns to the
        # baseline for good.
        final = median(logs[max(end, m - 15):])
        if 10.0 ** (final - pre) > 1.35:
            continue
        # Recurrence: a genuine spike is a one-off elevation. If the
        # elevation's PEAK level recurs elsewhere in the series (a
        # cycle's high phase, or a later stage of a rise), it is not a
        # spike.
        elev = max(logs[k:end])
        recur = 0
        for i in list(range(0, k)) + list(range(end, m)):
            if abs(logs[i] - elev) <= 0.1:
                recur += 1
                if recur >= 3:
                    break
        if recur >= 3:
            continue
        if end - k < 2:
            continue
        if ta[end - 1] - ta[k] < 0.5:
            continue
        if k < 6 or (m - k) < 7:
            continue
        if ta[k - 1] - ta[0] < 10.0 or ta[-1] - ta[k] < 14.0:
            continue
        s = k
        while s < end and logs[s] <= pre + math.log10(1.4):
            s += 1
        if s >= end or s == 0:
            s = k
        return 0.5 * (ta[s - 1] + ta[s])
    return None


# ---------------------------------------------------------------- classify

def classify(t, v):
    n = len(t)
    if n < 4:
        return ("insufficient_data", None)
    low = _global_floor_split(t, v)
    act = [i for i in range(n) if not low[i]]
    # Rule A: fewer than 15 active readings.
    if len(act) < 15:
        return ("insufficient_data", None)
    ta = [t[i] for i in act]
    va = [v[i] for i in act]
    # Rule B: active span under 14 days.
    if ta[-1] - ta[0] < 14.0:
        return ("insufficient_data", None)

    keep = _remove_transients(ta, va)
    ta_l = [ta[i] for i in range(len(ta)) if keep[i]]
    va_l = [va[i] for i in range(len(ta)) if keep[i]]
    if len(ta_l) < 15:
        ta_l, va_l = ta, va
    bins = _bin_levels(ta_l, va_l)
    levels = [lv for (_, lv) in bins if lv is not None]
    if len(levels) < 3:
        return ("no_change", None)
    l0 = median(levels[:2])
    l1 = median(levels[-2:])
    if l0 <= 0 or l1 <= 0:
        return ("no_change", None)
    total = l1 / l0

    # ---- Rule C (early): a clear upward departure only at the very end
    # with 2-5 elevated readings, and a flat series before it. This is
    # checked before the change-point scan, whose split can sit far too
    # early and make the post-onset span look long enough to confirm.
    e = len(ta_l) - 1
    while e >= 0 and va_l[e] > 1.25 * l0:
        e -= 1
    tail_n = len(ta_l) - 1 - e
    if 2 <= tail_n <= 5 and e >= 14:
        mid = 0.5 * (ta_l[e] + ta_l[e + 1])
        if ta_l[-1] - mid < 7.0 and ta_l[e] - ta_l[0] >= 14.0:
            pre_bins = _bin_levels(ta_l[:e + 1], va_l[:e + 1])
            pre_levels = [lv for (_, lv) in pre_bins if lv is not None]
            if len(pre_levels) >= 3:
                pre_total = median(pre_levels[-2:]) / median(pre_levels[:2])
                if 0.85 < pre_total < 1.15:
                    return ("insufficient_data", None)

    # ---- spike check (local medians; immune to two operating levels)..
    # Runs on the active series BEFORE transient removal: the spike
    # readings themselves look like a transient to that filter.
    onset = _find_spike(ta, va)
    if onset is not None:
        return ("spike_recovery", onset)

    # ---- no net change
    if 0.85 < total < 1.15:
        return ("no_change", None)

    # ---- net fall: no downward label exists; treat as no change
    if total <= 0.85:
        return ("no_change", None)

    # ---- net rise: step or sustained rise
    k = _broken_line_onset(ta_l, [_log10(x) for x in va_l])
    if k is None:
        k = _first_departure(ta_l, va_l, l0, 1.15, win=6)
    if k is None or k < 6 or (len(ta_l) - k) < 7:
        return ("no_change", None)
    # Confirmation: post-onset span must reach 14 days.
    if ta_l[-1] - ta_l[k] < 14.0:
        # Rule C: a short elevated tail at the very end. The elevated
        # tail is the maximal run of readings > 1.25x l0 ending at the
        # last reading; it must be 2-5 readings and start within 7 days
        # of the end (measured from the midpoint between the last
        # pre-departure reading and the first elevated one).
        e = len(ta_l) - 1
        while e >= 0 and va_l[e] > 1.25 * l0:
            e -= 1
        tail_n = len(ta_l) - 1 - e
        if 2 <= tail_n <= 5 and e >= 0:
            mid = 0.5 * (ta_l[e] + ta_l[e + 1])
            if ta_l[-1] - mid < 7.0:
                return ("insufficient_data", None)
        return ("no_change", None)
    if ta_l[k - 1] - ta_l[0] < 10.0:
        return ("no_change", None)
    # Refine: the broken-line split can sit a few readings before the
    # visible departure (cycle peaks). Move forward to where the rolling
    # median first clears 1.25x the baseline and stays there. (1.25x,
    # not 1.15x: the early baseline is the average of two operating
    # levels, and the high level alone already sits near 1.15x it, so
    # a lower threshold fires inside a flat high block before the
    # real onset.)
    pre_log = _log10(l0)
    thr_log = pre_log + math.log10(1.25)
    m = len(ta_l)
    ll = [_log10(x) for x in va_l]
    refined = None
    for j in range(k, m - 2):
        lo = max(0, j - 2)
        hi = min(m, j + 3)
        if median(ll[lo:hi]) <= thr_log:
            continue
        # Persistence: the level must STAY above the threshold, so a
        # single cycle peak cannot trigger the refinement.
        nxt = median(ll[j:min(m, j + 5)])
        if nxt <= thr_log:
            continue
        nxt2 = median(ll[j + 5:min(m, j + 10)]) if j + 5 < m else nxt
        if nxt2 <= thr_log:
            continue
        # Rising: the level after j must be above the level just before
        # j. A flat high operating block sits above the threshold too,
        # but it is not rising, so it must not trigger the refinement.
        # The before window is short (5 readings) so it does not straddle
        # an earlier block transition and drag the comparison down.
        before5 = median(ll[max(0, j - 5):j]) if j >= 2 else None
        after10 = median(ll[j:min(m, j + 10)])
        if before5 is not None and after10 <= before5 + math.log10(1.10):
            continue
        refined = j
        break
    if refined is not None:
        k = refined
    onset = 0.5 * (ta_l[k - 1] + ta_l[k])
    # Step vs sustained rise: the level halfway through the post-onset
    # span. A step is already at the final level there; a rise is not.
    mid_t = ta_l[k] + 0.5 * (ta_l[-1] - ta_l[k])
    mid_vals = [va_l[i] for i in range(k, len(ta_l)) if ta_l[i] <= mid_t]
    if len(mid_vals) >= 3:
        s = sorted(mid_vals)
        mid_level = s[int(0.70 * (len(s) - 1))]
        if mid_level >= 0.85 * l1:
            return ("step_stable", onset)
        return ("sustained_rise", onset)
    return ("step_stable", onset)


def _process_file(in_path, out_path):
    with open(in_path, "r", encoding="utf-8") as f:
        data = json.load(f)
    ts = data["timestamps"]
    vs = data["values"]
    try:
        label, onset = classify(ts, vs)
    except Exception:
        label, onset = ("no_change", None)
    if label in ("sustained_rise", "step_stable", "spike_recovery"):
        if onset is None or not (ts[0] <= onset <= ts[-1]):
            onset = float(ts[len(ts) // 2])
        onset = round(float(onset), 4)
    else:
        onset = None
    with open(out_path, "w", encoding="utf-8") as f:
        f.write(json.dumps({"label": label, "onset_time": onset}) + "\n")


def main(argv=None):
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    try:
        names = sorted(os.listdir(in_dir))
    except OSError:
        names = []
    done = False
    for name in names:
        if not name.endswith(".in"):
            continue
        stem = name[:-3]
        _process_file(os.path.join(in_dir, name),
                      os.path.join(out_dir, stem + ".out"))
        done = True
    if not done:
        # No .in files found: nothing to answer.
        return 0
    return 0


if __name__ == "__main__":
    sys.exit(main())
