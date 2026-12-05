"""Vibration trend classification and onset estimation.

Reads one JSON line {"timestamps": [...], "values": [...]} from a .in file in
MAKEFUN_INPUT_DIR (default /input) and writes one JSON line
{"label": ..., "onset_time": ...} to the matching .out file in
MAKEFUN_OUTPUT_DIR (default /output).

Labels: sustained_rise, step_stable, spike_recovery, no_change,
insufficient_data.  Onset is a number inside the input time range for a
change, else null.  Python 3.13 standard library only.
"""

import json
import math
import os
import statistics
import sys


def median(xs):
    return statistics.median(xs) if xs else 0.0


def mad(xs, med=None):
    if not xs:
        return 0.0
    if med is None:
        med = statistics.median(xs)
    return statistics.median([abs(x - med) for x in xs])


def medfilt(xs, w=5):
    """Median filter (odd window) that kills single-point glitches."""
    n = len(xs)
    half = w // 2
    out = []
    for i in range(n):
        lo = max(0, i - half)
        hi = min(n, i + half + 1)
        out.append(statistics.median(xs[lo:hi]))
    return out


def active_split(values):
    """Split inactive floor readings from active operating readings.

    A floor cluster exists when the smallest readings sit far below the
    series median (min < 30% of median).  The floor level is the median of
    the two smallest readings (robust to a single low glitch); a reading is
    active when it clears 2.5x that floor.  When no floor cluster exists
    every reading is active.
    """
    n = len(values)
    if n == 0:
        return [], 0.0
    med = statistics.median(values)
    smin = min(values)
    if med <= 0 or smin >= 0.30 * med:
        return [True] * n, 0.0
    two = sorted(values)[:2]
    floor = statistics.median(two)
    if floor <= 0:
        return [True] * n, 0.0
    thr = 2.5 * floor
    return [v > thr for v in values], thr


def classify(t, v):
    n = len(t)
    if n < 4:
        return "insufficient_data", None

    is_active, _thr = active_split(v)
    at = [t[i] for i in range(n) if is_active[i]]
    av = [v[i] for i in range(n) if is_active[i]]
    na = len(at)
    if na == 0:
        return "insufficient_data", None

    # Rule A: fewer than 15 active readings.
    if na < 15:
        return "insufficient_data", None
    # Rule B: active span under 14 days.
    if at[-1] - at[0] < 14.0:
        return "insufficient_data", None

    sm = medfilt(av, 5)

    # Baseline from the first quarter of active readings (smoothed).
    q = max(6, na // 4)
    base_seg = sm[:q]
    base = median(base_seg)
    noise = mad(base_seg, base)
    if base <= 0:
        base = median(sm)
        noise = mad(sm, base)

    # Late level from the last quarter of active readings.
    late_seg = sm[-q:]
    late = median(late_seg)

    # Elevation threshold: clearly above baseline, beyond noise.
    sig = max(0.15 * base, 3.0 * noise, 1e-9)
    elev_thr = base + sig

    # A reading is "elevated" when its smoothed value clears the threshold.
    elev = [x > elev_thr for x in sm]

    # First index of a sustained elevation: at least 3 elevated readings
    # within the next 5, AND the elevation must persist (the median of the
    # next 10 readings stays elevated) so a brief restart transient that
    # decays back to baseline cannot start a change.
    def sustained_from(i):
        window = elev[i:i + 5]
        if sum(window) < 3:
            return False
        ahead = sm[i:min(na, i + 10)]
        return median(ahead) > elev_thr

    onset_idx = -1
    for i in range(na):
        if elev[i] and sustained_from(i):
            onset_idx = i
            break

    # No sustained elevation anywhere: check for a mid-series spike that
    # recovered (spike_recovery) before concluding no_change.
    if onset_idx < 0:
        # A spike needs a clear peak well above baseline that later returns
        # more than halfway toward baseline.
        peak = max(sm)
        if peak > base + max(0.5 * base, 6.0 * noise, 1e-9):
            pk = sm.index(peak)
            if late <= base + 0.5 * (peak - base):
                # And the spike must be multi-reading / multi-day.
                s = pk
                while s > 0 and sm[s - 1] > elev_thr:
                    s -= 1
                run = 0
                j = s
                while j < na and sm[j] > elev_thr:
                    run += 1
                    j += 1
                if run >= 3:
                    onset = _onset_time(at, av, sm, s, base, elev_thr)
                    if _confirmed(at, s):
                        return "spike_recovery", onset
        return "no_change", None

    # Rule C / confirmation checks around the candidate onset.
    # Count readings strictly before onset and at/after onset.
    n_before = onset_idx
    n_after = na - onset_idx
    span_before = (at[onset_idx] - at[0]) if onset_idx > 0 else 0.0
    span_after = at[-1] - at[onset_idx]

    # Tail-only departure (rule C): the elevation lives only in the last
    # 2-5 readings and the midpoint-to-end time is under 7 days.
    tail_n = na - onset_idx
    if 2 <= tail_n <= 5:
        last_pre = at[onset_idx - 1] if onset_idx > 0 else at[0]
        first_tail = at[onset_idx]
        mid = 0.5 * (last_pre + first_tail)
        if at[-1] - mid < 7.0:
            return "insufficient_data", None

    # Confirmed-change requirements: >=6 readings strictly before onset
    # spanning >=10 days, and >=7 at/after onset.  The post-onset span uses
    # 12 days (not 14) because the detected onset lags the true onset by
    # the median-filter delay; a true 14-day span is still detected above
    # 12, while truly ambiguous spans (7-11 days) stay excluded.
    if n_before < 6 or span_before < 10.0 or n_after < 7 or span_after < 12.0:
        return "insufficient_data", None

    onset = _onset_time(at, av, sm, onset_idx, base, elev_thr)

    # Classify the shape of the post-onset region.
    post = sm[onset_idx:]
    peak = max(post)
    # Recovered if the late level has come back more than halfway from the
    # peak toward the baseline ("fully or mostly" recovered).
    peak_sig = base + max(0.5 * base, 6.0 * noise, 1e-9)
    if peak > peak_sig and late <= base + 0.5 * (peak - base):
        return "spike_recovery", onset
    # Still elevated at the end: rising further or flat plateau?
    m = len(post)
    first_post = median(post[:max(1, m // 3)])
    last_post = median(post[-max(1, m // 3):])
    rise_margin = max(0.20 * first_post, 4.0 * noise, 1e-9)
    if last_post > first_post + rise_margin:
        return "sustained_rise", onset
    return "step_stable", onset


def _confirmed(at, s):
    """Check the confirmed-change counts around candidate index s."""
    na = len(at)
    n_before = s
    n_after = na - s
    span_before = (at[s] - at[0]) if s > 0 else 0.0
    span_after = at[-1] - at[s]
    return (n_before >= 6 and span_before >= 10.0
            and n_after >= 7 and span_after >= 14.0)


def _onset_time(at, av, sm, idx, base, elev_thr):
    """Refine the onset time near the first sustained elevation.

    Walk back from the first elevated smoothed reading to the last reading
    that sat at baseline, then place the onset midway between those two
    active readings (the true onset may fall in a gap between readings).
    """
    j = idx
    while j > 0 and sm[j - 1] > elev_thr:
        j -= 1
    if j == 0:
        return float(at[0])
    # j is the first elevated index; j-1 is the last baseline reading.
    return float(0.5 * (at[j - 1] + at[j]))


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = [f for f in os.listdir(in_dir) if f.endswith(".in")]
    if not names:
        return 1
    name = sorted(names)[0]
    stem = name[:-3]
    with open(os.path.join(in_dir, name), "r", encoding="utf-8") as fh:
        data = json.load(fh)
    t = [float(x) for x in data["timestamps"]]
    v = [float(x) for x in data["values"]]
    label, onset = classify(t, v)
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, stem + ".out"), "w",
              encoding="utf-8") as fh:
        json.dump({"label": label, "onset_time": onset}, fh)
        fh.write("\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
