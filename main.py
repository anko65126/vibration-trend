#!/usr/bin/env python3
"""Classify an irregular vibration series: trend label + onset time.

Reads one JSON line per case from MAKEFUN_INPUT_DIR (default /input):
{"timestamps": [...elapsed days...], "values": [...amplitudes...]}
Writes {"label": ..., "onset_time": ...} per case to MAKEFUN_OUTPUT_DIR.

Method (standard library only):
  1. Split off low "floor" readings logged during inactive periods: the
     largest log10 gap in the lower half of the sorted values, when it is
     at least 0.15 dex, marks the floor/active boundary.
  2. Rules A/B: fewer than 15 active readings, or an active span under
     14 days, is insufficient_data.
  3. Find the onset by fitting, in log space, a single breakpoint: a
     constant level before it and either a new constant level (step) or
     a hinge that rises from the old level (rise). Prefix sums make
     every candidate breakpoint O(1); the breakpoint with the lowest SSE
     wins, and it must beat the no-change model by a clear margin.
  4. Shape from the post-onset thirds: a late level back near baseline
     after a clear peak is spike_recovery; a level still climbing in the
     last third is sustained_rise; a level that settles is step_stable.
  5. A departure with too few readings or too short a span after it is
     insufficient_data (rule C / the ambiguous zone), not a change.
"""
import json
import math
import os
import statistics

FLOOR_GAP_DEX = 0.15
IMPROVE_MIN = 0.25


def _median(xs):
    return statistics.median(xs)


def floor_threshold(values):
    """Geometric-mean threshold splitting floor readings from active ones."""
    ordered = sorted(values)
    n = len(ordered)
    best_gap, best_j = 0.0, -1
    for j in range(n - 1):
        if j + 1 >= n / 2:
            break
        gap = math.log10(ordered[j + 1]) - math.log10(ordered[j])
        if gap > best_gap:
            best_gap, best_j = gap, j
    if best_j >= 0 and best_gap >= FLOOR_GAP_DEX:
        return math.sqrt(ordered[best_j] * ordered[best_j + 1])
    return None


def _prefix(xs):
    s1, s2 = [0.0], [0.0]
    for x in xs:
        s1.append(s1[-1] + x)
        s2.append(s2[-1] + x * x)
    return s1, s2


def _sse_const(s1, s2, a, b):
    """SSE of xs[a:b] around their mean, from prefix sums."""
    n = b - a
    if n <= 0:
        return 0.0
    total = s1[b] - s1[a]
    return (s2[b] - s2[a]) - total * total / n


def _sse_hinge(pt, pt2, pty, py, py2, tt, j, n):
    """SSE of the hinge model y = a + b*max(0, t - t_j), b >= 0.

    Fitted by least squares over all points; prefix sums give every
    needed total in O(1).
    """
    tj = tt[j]
    m = n - j
    st = pt[n] - pt[j]
    stt = pt2[n] - pt2[j]
    sty = pty[n] - pty[j]
    sy = py[n] - py[0]
    syy = py2[n] - py2[0]
    sh = st - m * tj
    shh = stt - 2 * tj * st + m * tj * tj
    shy = sty - tj * (py[n] - py[j])
    den = n * shh - sh * sh
    if den <= 0:
        return None
    b = (n * shy - sh * sy) / den
    if b < 0:
        return None
    a = (sy - b * sh) / n
    sse = syy - a * sy - b * shy
    return max(0.0, sse)


def classify(timestamps, values):
    thr = floor_threshold(values)
    active = [(t, v) for t, v in zip(timestamps, values)
              if thr is None or v > thr]
    if len(active) < 15:
        return "insufficient_data", None
    if active[-1][0] - active[0][0] < 14:
        return "insufficient_data", None

    tt = [t for t, _ in active]
    ys = [math.log10(v) for _, v in active]
    n = len(active)
    py, py2 = _prefix(ys)
    pt, pt2 = _prefix(tt)
    pty = [0.0]
    for t, y in zip(tt, ys):
        pty.append(pty[-1] + t * y)
    null_sse = _sse_const(py, py2, 0, n)

    best_j, best_score = None, None
    for j in range(6, n - 6):
        if tt[j - 1] - tt[0] < 10 or tt[-1] - tt[j] < 14:
            continue
        pre_mean = py[j] / j
        post_mean = (py[n] - py[j]) / (n - j)
        if post_mean - pre_mean < 0.05:
            continue
        sse_step = _sse_const(py, py2, 0, j) + _sse_const(py, py2, j, n)
        sse_hinge = _sse_hinge(pt, pt2, pty, py, py2, tt, j, n)
        candidates = [sse_step]
        if sse_hinge is not None:
            candidates.append(sse_hinge * 1.05)
        score = min(candidates)
        if best_score is None or score < best_score:
            best_j, best_score = j, score
    if best_j is None or null_sse <= 0:
        return "no_change", None
    if 1.0 - best_score / null_sse < IMPROVE_MIN:
        return "no_change", None

    onset = best_j
    if n - onset < 7 or tt[-1] - tt[onset] < 14:
        # Rule C: a departure only at the very end, or the ambiguous zone
        # between rule C and a confirmed change.
        return "insufficient_data", None

    pre_vals = [v for _, v in active[max(0, onset - 12):onset]]
    m0 = _median(pre_vals)
    post_vals = [v for _, v in active[onset:]]
    third = max(1, len(post_vals) // 3)
    m1 = _median(post_vals[:third])
    m2 = _median(post_vals[third:2 * third])
    m3 = _median(post_vals[2 * third:])
    peak = max(m1, m2, m3)

    if peak / m0 > 1.4 and m3 / m0 < 1.35 and m3 < 0.8 * peak:
        label = "spike_recovery"
    elif m3 / m2 > 1.12 and m3 / m0 > 1.15:
        label = "sustained_rise"
    elif m3 / m0 > 1.15:
        label = "step_stable"
    else:
        return "no_change", None

    onset_time = (tt[onset - 1] + tt[onset]) / 2.0
    if label == "sustained_rise":
        # A gradual rise is hard to pin down in one space: the log-space
        # hinge fires early (it absorbs the pre-onset creep) while a
        # linear-space hinge fires late (it waits for a clear departure).
        # The truth sits between them, so average the two breakpoints.
        lv = [v for _, v in active]
        pv, pv2 = _prefix(lv)
        ptv = [0.0]
        for t, v in zip(tt, lv):
            ptv.append(ptv[-1] + t * v)
        best_lin, best_lin_sse = None, None
        for j in range(6, n - 6):
            if tt[j - 1] - tt[0] < 10 or tt[-1] - tt[j] < 14:
                continue
            sse = _sse_hinge(pt, pt2, ptv, pv, pv2, tt, j, n)
            if sse is None:
                continue
            if best_lin_sse is None or sse < best_lin_sse:
                best_lin, best_lin_sse = j, sse
        if best_lin is not None:
            lin_time = (tt[best_lin - 1] + tt[best_lin]) / 2.0
            onset_time = (onset_time + lin_time) / 2.0
    return label, onset_time


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(in_dir, name), encoding="utf-8") as f:
            case = json.load(f)
        label, onset_time = classify(case["timestamps"], case["values"])
        stem = name[:-3]
        with open(os.path.join(out_dir, stem + ".out"), "w",
                  encoding="utf-8") as f:
            f.write(json.dumps({"label": label, "onset_time": onset_time}))


if __name__ == "__main__":
    main()
