"""Vibration trend classification and onset estimation.

Reads each .in JSON case from MAKEFUN_INPUT_DIR (default /input) and writes
the matching .out JSON answer to MAKEFUN_OUTPUT_DIR (default /output).
"""
import json, os, sys
import math, bisect

MAG = 0.15  # minimum clear departure in log units

def _med(a):
    s = sorted(a)
    n = len(s)
    if n == 0:
        return 0.0
    m = n // 2
    if n % 2:
        return s[m]
    return 0.5 * (s[m - 1] + s[m])

def _quant(a, q):
    s = sorted(a)
    n = len(s)
    if n == 0:
        return 0.0
    if n == 1:
        return s[0]
    pos = q * (n - 1)
    lo = int(pos)
    hi = min(lo + 1, n - 1)
    return s[lo] + (s[hi] - s[lo]) * (pos - lo)

def _mad(a, center):
    return _med([abs(x - center) for x in a])

def _floor_split(sy, order=None, tt=None):
    """Find a floor split in sorted sy. Returns bk (low-cluster size) or -1."""
    n = len(sy)
    if n < 8:
        return -1
    ps = [0.0] * (n + 1)
    ps2 = [0.0] * (n + 1)
    for i, v in enumerate(sy):
        ps[i + 1] = ps[i] + v
        ps2[i + 1] = ps2[i] + v * v
    total_span = (tt[-1] - tt[0]) if tt else 0.0
    best_bk = -1
    best_score = None
    for bk in range(2, n - 4):
        gap = sy[bk] - sy[bk - 1]
        if gap < 0.3:
            continue
        m1 = ps[bk] / bk
        m2 = (ps[n] - ps[bk]) / (n - bk)
        S = m2 - m1
        if S < 0.9:
            continue
        ss = (ps2[bk] - bk * m1 * m1) + ((ps2[n] - ps2[bk]) - (n - bk) * m2 * m2)
        sw = math.sqrt(max(ss, 0.0) / n)
        if S < 3.2 * sw:
            continue
        lo_q90 = sy[min(bk - 1, int(0.9 * bk))]
        hi_q10 = sy[min(n - 1, bk + int(0.1 * (n - bk)))]
        if lo_q90 >= hi_q10 - 0.25:
            continue
        # glitch guard: a small high cluster of isolated points scattered over
        # the whole timeline is high glitches, not an active cluster.
        if order is not None and tt is not None and (n - bk) <= 10:
            hi_idx = sorted(order[bk:])
            adj = sum(1 for a, b in zip(hi_idx, hi_idx[1:]) if b == a + 1)
            hi_span = tt[hi_idx[-1]] - tt[hi_idx[0]] if hi_idx else 0.0
            if adj == 0 and total_span > 0 and hi_span > 0.5 * total_span:
                continue
        score = S - 2.0 * sw + gap
        if best_score is None or score > best_score:
            best_score = score
            best_bk = bk
    return best_bk

def _floor_set(t, y):
    """Return set of indices judged inactive-floor readings (excluded from shape)."""
    n = len(y)
    floor = set()
    protected = set()  # points known not-floor (e.g. spike block)
    for it in range(4):
        rest = [i for i in range(n) if i not in floor and i not in protected]
        if len(rest) < 8:
            break
        order = sorted(rest, key=lambda i: y[i])
        sy = [y[i] for i in order]
        bk = _floor_split(sy, order, t)
        if bk < 2:
            break
        # separation S for prefix guard
        lo_vals = sy[:bk]
        hi_vals = sy[bk:]
        S = (sum(hi_vals) / len(hi_vals)) - (sum(lo_vals) / len(lo_vals))
        low = order[:bk]
        high = order[bk:]
        low_sorted = sorted(low)
        high_sorted = sorted(high)
        prefix_only = low_sorted[-1] < high_sorted[0]
        high_contig = (high_sorted[-1] - high_sorted[0] + 1) == len(high_sorted)
        interior = high_sorted[0] > 0 and high_sorted[-1] < n - 1
        if high_contig and interior and len(high) >= 2 and S < 1.6:
            # high cluster is a localized interior block -> spike-like; low is baseline.
            protected.update(high)
            continue
        if prefix_only and S < 1.6:
            break  # likely a step/rise prefix, not floor
        if prefix_only and it > 0:
            break  # a later prefix split is the baseline before a rise/step, not floor
        if prefix_only:
            # Rise prefix: high cluster itself rises from its first readings
            # -> low cluster is earlier baseline. But if the high cluster
            # starts with a flat baseline segment, that segment is the
            # baseline and the low cluster is an inactive floor block
            # before it, even when a later step/rise lifts the high tail.
            ht = [t[i] for i in high_sorted]
            hy = [y[i] for i in high_sorted]
            if len(ht) >= 6 and ht[-1] > ht[0]:
                third = max(1, len(hy) // 3)
                rise_hi = _med(hy[-third:]) - _med(hy[:third])
                if rise_hi > 0.3:
                    ne = 0
                    while ne < len(ht) and ht[ne] < ht[0] + 8.0:
                        ne += 1
                    ne = max(ne, min(6, len(ht)))
                    half = max(1, ne // 2)
                    flat_early = ne >= 5 and abs(_med(hy[half:ne]) - _med(hy[:half])) < 0.15
                    if not flat_early:
                        break
        floor.update(low)
    return floor

def _inactive_set(t, y, floor):
    """Floor readings that count as inactive for A/B.

    An isolated interior floor reading flanked by active readings is a
    low glitch during an active period, not an inactive period, however
    many such glitches occur. Floor readings in a run of >=2, or at
    either edge, count as inactive.
    """
    n = len(y)
    if not floor:
        return set()
    inactive = set()
    run = []
    for i in sorted(floor) + [None]:
        if run and (i is None or i != run[-1] + 1):
            if len(run) >= 2 or run[0] == 0 or run[0] == n - 1:
                inactive.update(run)
            run = []
        if i is not None:
            run.append(i)
    return inactive

def _seg_costs(y):
    n = len(y)
    ps = [0.0] * (n + 1)
    ps2 = [0.0] * (n + 1)
    for i, v in enumerate(y):
        ps[i + 1] = ps[i] + v
        ps2[i + 1] = ps2[i] + v * v
    def C(a, b):
        if b - a <= 0:
            return 0.0
        s = ps[b] - ps[a]
        return (ps2[b] - ps2[a]) - s * s / (b - a)
    return C

def _lin_costs(t, y):
    n = len(y)
    pt = [0.0] * (n + 1)
    ptt = [0.0] * (n + 1)
    py = [0.0] * (n + 1)
    pyy = [0.0] * (n + 1)
    pty = [0.0] * (n + 1)
    for i in range(n):
        ti = t[i]
        yi = y[i]
        pt[i + 1] = pt[i] + ti
        ptt[i + 1] = ptt[i] + ti * ti
        py[i + 1] = py[i] + yi
        pyy[i + 1] = pyy[i] + yi * yi
        pty[i + 1] = pty[i] + ti * yi
    def fit(a, b):
        m = b - a
        if m < 3:
            s = py[b] - py[a]
            return ((pyy[b] - pyy[a]) - s * s / m if m else 0.0), 0.0, (s / m if m else 0.0)
        st = pt[b] - pt[a]
        stt = ptt[b] - ptt[a]
        sy = py[b] - py[a]
        syy = pyy[b] - pyy[a]
        sty = pty[b] - pty[a]
        den = m * stt - st * st
        if den <= 0:
            return syy - sy * sy / m, 0.0, sy / m
        slope = (m * sty - st * sy) / den
        inter = (sy - slope * st) / m
        if slope < 0:
            return syy - sy * sy / m, 0.0, sy / m
        cost = syy - 2 * inter * sy - 2 * slope * sty + m * inter * inter + 2 * inter * slope * st + slope * slope * stt
        return max(cost, 0.0), slope, inter
    return fit

def _theil_sen(t, y):
    n = len(y)
    if n < 3:
        return 0.0
    # bin to <=60 points for speed/robustness
    if n > 60:
        nb = 60
        bt = []
        by = []
        for b in range(nb):
            a = b * n // nb
            c = (b + 1) * n // nb
            if c > a:
                bt.append(_med(t[a:c]))
                by.append(_med(y[a:c]))
        t, y = bt, by
        n = len(y)
    slopes = []
    for i in range(n):
        for j in range(i + 1, n):
            if t[j] > t[i]:
                slopes.append((y[j] - y[i]) / (t[j] - t[i]))
    if not slopes:
        return 0.0
    return _med(slopes)

def classify(t, v):
    n = len(t)
    if n < 4:
        return ("insufficient_data", None)
    y = [math.log(x) if x > 0 else -30.0 for x in v]
    floor = _floor_set(t, y)
    inactive = _inactive_set(t, y, floor)
    active_idx = [i for i in range(n) if i not in inactive]
    if len(active_idx) < 15:
        return ("insufficient_data", None)
    if t[active_idx[-1]] - t[active_idx[0]] < 14.0:
        return ("insufficient_data", None)
    shape_idx = [i for i in range(n) if i not in floor]
    if len(shape_idx) < 10:
        shape_idx = active_idx[:]
    if len(shape_idx) > 4000:
        step = (len(shape_idx) + 3999) // 4000
        shape_idx = shape_idx[::step]
    ts = [t[i] for i in shape_idx]
    ys = [y[i] for i in shape_idx]
    m = len(ts)
    if m < 10:
        return ("no_change", None)
    # median filter (window 5) for scans
    yf = []
    for i in range(m):
        a = max(0, i - 2)
        b = min(m, i + 3)
        yf.append(_med(ys[a:b]))
    C = _seg_costs(yf)
    fit = _lin_costs(ts, yf)
    # step scan
    k_step = -1
    best_step = None
    for k in range(4, m - 3):
        c = C(0, k) + C(k, m)
        if best_step is None or c < best_step:
            best_step = c
            k_step = k
    # rise scan
    k_rise = -1
    best_rise = None
    rise_slope = 0.0
    rise_inter = 0.0
    for k in range(4, m - 4):
        lc, sl, ic = fit(k, m)
        c = C(0, k) + lc
        if best_rise is None or c < best_rise:
            best_rise = c
            k_rise = k
            rise_slope = sl
            rise_inter = ic
    # spike scan: bump candidates maximizing min(mid-pre, mid-tail) mean elevations
    def _bump_candidates(tt, yy, mm):
        ps = [0.0] * (mm + 1)
        for i, val in enumerate(yy):
            ps[i + 1] = ps[i] + val
        per_k1 = []
        for k1 in range(4, mm - 5):
            pre_m = ps[k1] / k1
            bk2 = -1
            best = None
            for k2 in range(k1 + 3, mm - 2):
                if tt[k2 - 1] - tt[k1] < 1.5:
                    continue
                mid_m = (ps[k2] - ps[k1]) / (k2 - k1)
                tail_m = (ps[mm] - ps[k2]) / (mm - k2)
                score = min(mid_m - pre_m, mid_m - tail_m)
                if best is None or score > best:
                    best = score
                    bk2 = k2
            if bk2 >= 0 and best is not None and best > 0.05:
                per_k1.append((best, k1, bk2))
        per_k1.sort(reverse=True)
        cands = []
        for score, k1, k2 in per_k1:
            if all(abs(k1 - c[1]) >= 5 for c in cands):
                cands.append((score, k1, k2))
            if len(cands) >= 8:
                break
        return cands
    if m > 700:
        nb = 700
        bt = []
        by = []
        bidx = []
        for b in range(nb):
            a = b * m // nb
            c = (b + 1) * m // nb
            if c > a:
                bt.append(_med(ts[a:c]))
                by.append(_med(yf[a:c]))
                bidx.append(a)
        sp_cands = [(s, bidx[k1], bidx[k2]) for s, k1, k2 in _bump_candidates(bt, by, len(by))]
    else:
        sp_cands = _bump_candidates(ts, yf, m)

    def seg_med(a, b):
        return _med(ys[a:b])

    def qdiffs(a, b, c, d):
        pre = ys[a:b]
        post = ys[c:d]
        return [_quant(post, q) - _quant(pre, q) for q in (0.35, 0.5, 0.65)]

    def seg_diff(a, b, c, d):
        return _med(qdiffs(a, b, c, d))

    def sigma_pooled(a, b, c, d):
        pre = yf[a:b]
        post = yf[c:d]
        pm = _med(pre)
        qm = _med(post)
        res = [abs(x - pm) for x in pre] + [abs(x - qm) for x in post]
        return 1.4826 * _med(res)

    def clear(a, b, c, d):
        ds = qdiffs(a, b, c, d)
        diff = _med(ds)
        if diff <= MAG:
            return False, diff
        if min(ds) < 0.3 * diff:
            return False, diff
        sig = sigma_pooled(a, b, c, d)
        n1 = b - a
        n2 = d - c
        se = sig * math.sqrt(1.0 / max(n1, 1) + 1.0 / max(n2, 1)) * 2.0
        return (diff > 2.2 * se), diff

    def confirmable(k):
        pre_c = k
        post_c = m - k
        pre_span = ts[k - 1] - ts[0] if k >= 1 else 0.0
        post_span = ts[m - 1] - ts[k] if k < m else 0.0
        return (pre_c >= 5 and pre_span >= 8.0 and post_c >= 6 and post_span >= 10.0)

    def onset_mid(k):
        if k <= 0:
            return ts[0]
        if k >= m:
            return ts[m - 1]
        return 0.5 * (ts[k - 1] + ts[k])

    def _bin_series(nb):
        bt = []
        by = []
        bidx = []
        for b in range(nb):
            a = b * m // nb
            c = (b + 1) * m // nb
            if c > a:
                bt.append(_med(ts[a:c]))
                by.append(_med(yf[a:c]))
                bidx.append(a)
        return bt, by, bidx

    _seg_cache = {}

    def step_seg():
        """(j,k) from const,const,const scan."""
        if "step" in _seg_cache:
            return _seg_cache["step"]
        if m > 900:
            bt, by, bidx = _bin_series(900)
            Cb = _seg_costs(by)
            mm = len(by)
            best = None
            bj = bk = -1
            for k in range(4, mm - 3):
                bc = Cb(0, k)
                jj = 0
                for j in range(3, k - 2):
                    c = Cb(0, j) + Cb(j, k)
                    if c < bc:
                        bc = c
                        jj = j
                tot = bc + Cb(k, mm)
                if best is None or tot < best:
                    best = tot
                    bj = jj
                    bk = k
            res = (bidx[bj] if bj > 0 else 0, bidx[bk])
        else:
            best = None
            bj = bk = -1
            for k in range(4, m - 3):
                bc = C(0, k)
                jj = 0
                for j in range(3, k - 2):
                    c = C(0, j) + C(j, k)
                    if c < bc:
                        bc = c
                        jj = j
                tot = bc + C(k, m)
                if best is None or tot < best:
                    best = tot
                    bj = jj
                    bk = k
            res = (bj, bk)
        _seg_cache["step"] = res
        return res

    def rise_seg():
        """(j,k) from const,const,continuous-quadratic scan."""
        if "rise" in _seg_cache:
            return _seg_cache["rise"]
        if m > 700:
            bt, by, bidx = _bin_series(700)
            Cb = _seg_costs(by)
            mm = len(by)
            bj, bk = _rise_scan(bt, by, Cb, mm)
            res = (bidx[bj] if bj > 0 else 0, bidx[bk]) if bk >= 0 else (0, k_rise)
        else:
            bj, bk = _rise_scan(ts, yf, C, m)
            res = (bj, bk) if bk >= 0 else (0, k_rise)
        _seg_cache["rise"] = res
        return res

    def step_onset_idx(diff):
        j, k = step_seg()
        if j > 0 and k > j:
            L1 = _med(ys[0:j])
            L2 = _med(ys[j:k])
            L3 = _med(ys[k:m])
            if (L2 - L1) > 0.5 * max(L3 - L1, 1e-9) and (L2 - L1) > 0.6 * MAG:
                return local_onset(j, diff)
        return local_onset(k, diff)

    def rise_onset_time():
        j, k = rise_seg()
        o4 = onset_mid(k)
        # second estimator: single-median huber pre cost + constrained quad
        if m > 700:
            bt, by, bidx = _bin_series(700)
            mm = len(by)
            bk2 = _rise_scan2(bt, by, mm)
            o2 = 0.5 * (bt[bk2 - 1] + bt[bk2]) if 0 < bk2 < mm else o4
        else:
            bk2 = _rise_scan2(ts, yf, m)
            o2 = onset_mid(bk2) if bk2 > 0 else o4
        return 0.35 * o2 + 0.65 * o4

    def _rise_scan2(tt, yy, mm):
        # prefix medians
        pmed = [0.0] * (mm + 1)
        s = []
        for k in range(1, mm + 1):
            bisect.insort(s, yy[k - 1])
            nn = len(s)
            pmed[k] = s[nn // 2] if nn % 2 else 0.5 * (s[nn // 2 - 1] + s[nn // 2])
        # prefix sums for quad fits
        P = [[0.0] * (mm + 1) for _ in range(5)]
        Q = [[0.0] * (mm + 1) for _ in range(3)]
        R = [0.0] * (mm + 1)
        SY = [0.0] * (mm + 1)
        for i in range(mm):
            ti = tt[i]
            yi = yy[i]
            tp = 1.0
            for p in range(5):
                P[p][i + 1] = P[p][i] + tp
                tp *= ti
            Q[0][i + 1] = Q[0][i] + yi
            Q[1][i + 1] = Q[1][i] + ti * yi
            Q[2][i + 1] = Q[2][i] + ti * ti * yi
            R[i + 1] = R[i] + yi * yi
            SY[i + 1] = SY[i] + yi
        def quadcost(k, a):
            tau = tt[k]
            cnt = mm - k
            s1 = (P[1][mm] - P[1][k]) - cnt * tau
            s2 = (P[2][mm] - P[2][k]) - 2 * tau * (P[1][mm] - P[1][k]) + cnt * tau * tau
            s3 = (P[3][mm] - P[3][k]) - 3 * tau * (P[2][mm] - P[2][k]) + 3 * tau * tau * (P[1][mm] - P[1][k]) - cnt * tau ** 3
            s4 = (P[4][mm] - P[4][k]) - 4 * tau * (P[3][mm] - P[3][k]) + 6 * tau * tau * (P[2][mm] - P[2][k]) - 4 * tau ** 3 * (P[1][mm] - P[1][k]) + cnt * tau ** 4
            sy = SY[mm] - SY[k]
            suy = (Q[1][mm] - Q[1][k]) - tau * sy
            su2y = (Q[2][mm] - Q[2][k]) - 2 * tau * (Q[1][mm] - Q[1][k]) + tau * tau * sy
            w1 = suy - a * s1
            w2 = su2y - a * s2
            ww = (R[mm] - R[k]) - 2 * a * sy + cnt * a * a
            U = tt[mm - 1] - tau
            best = ww
            if s2 > 0:
                b = w1 / s2
                if b > 0:
                    best = min(best, ww - b * w1)
            if s4 > 0:
                c = w2 / s4
                if c > 0:
                    best = min(best, ww - c * w2)
            det = s2 * s4 - s3 * s3
            if det > 0:
                b = (w1 * s4 - w2 * s3) / det
                c = (s2 * w2 - s3 * w1) / det
                if b >= 0 and b + 2 * c * U >= 0:
                    best = min(best, ww - b * w1 - c * w2)
            return max(best, 0.0)
        best = None
        bk = -1
        for k in range(6, mm - 5):
            a = pmed[k]
            pre = 0.0
            for i in range(k):
                d = yy[i] - a
                if d < 0:
                    d = -d
                pre += d * d if d < 0.25 else 0.5 * d - 0.0625
            tot = pre + quadcost(k, a)
            if best is None or tot < best:
                best = tot
                bk = k
        return bk

    def _rise_scan(tt, yy, CC, mm):
        # prefix sums for quadratic fits
        P = [[0.0] * (mm + 1) for _ in range(5)]
        Q = [[0.0] * (mm + 1) for _ in range(3)]
        R = [0.0] * (mm + 1)
        SY = [0.0] * (mm + 1)
        for i in range(mm):
            ti = tt[i]
            yi = yy[i]
            tp = 1.0
            for p in range(5):
                P[p][i + 1] = P[p][i] + tp
                tp *= ti
            Q[0][i + 1] = Q[0][i] + yi
            Q[1][i + 1] = Q[1][i] + ti * yi
            Q[2][i + 1] = Q[2][i] + ti * ti * yi
            R[i + 1] = R[i] + yi * yi
            SY[i + 1] = SY[i] + yi
        def quadcost(k, a):
            tau = tt[k]
            cnt = mm - k
            # sums of u^p, u=t-tau over i>=k
            s1 = (P[1][mm] - P[1][k]) - cnt * tau
            s2 = (P[2][mm] - P[2][k]) - 2 * tau * (P[1][mm] - P[1][k]) + cnt * tau * tau
            s3 = (P[3][mm] - P[3][k]) - 3 * tau * (P[2][mm] - P[2][k]) + 3 * tau * tau * (P[1][mm] - P[1][k]) - cnt * tau ** 3
            s4 = (P[4][mm] - P[4][k]) - 4 * tau * (P[3][mm] - P[3][k]) + 6 * tau * tau * (P[2][mm] - P[2][k]) - 4 * tau ** 3 * (P[1][mm] - P[1][k]) + cnt * tau ** 4
            sy = SY[mm] - SY[k]
            suy = (Q[1][mm] - Q[1][k]) - tau * sy
            su2y = (Q[2][mm] - Q[2][k]) - 2 * tau * (Q[1][mm] - Q[1][k]) + tau * tau * sy
            w1 = suy - a * s1
            w2 = su2y - a * s2
            ww = (R[mm] - R[k]) - 2 * a * sy + cnt * a * a
            U = tt[mm - 1] - tau
            best = ww
            if s2 > 0:
                b = w1 / s2
                if b > 0:
                    best = min(best, ww - b * w1)
            if s4 > 0:
                c = w2 / s4
                if c > 0:
                    best = min(best, ww - c * w2)
            det = s2 * s4 - s3 * s3
            if det > 0:
                b = (w1 * s4 - w2 * s3) / det
                c = (s2 * w2 - s3 * w1) / det
                if b >= 0 and b + 2 * c * U >= 0:
                    best = min(best, ww - b * w1 - c * w2)
            return max(best, 0.0)
        # Segment median for the chosen (bj, k) only: the full insertion
        # matrix entry med[bj][k] equals _med(yy[bj:k]), so computing it
        # lazily per k gives identical results without O(mm^3) work.
        best = None
        bk = -1
        best_j = 0
        for k in range(8, mm - 5):
            bc = CC(0, k)
            bj = 0
            for j in range(4, k - 3):
                c = CC(0, j) + CC(j, k)
                if c < bc:
                    bc = c
                    bj = j
            a = _med(yy[bj:k])
            tot = bc + quadcost(k, a)
            if best is None or tot < best:
                best = tot
                bk = k
                best_j = bj
        return best_j, bk

    def local_onset(k3, diff):
        """Refine onset index k3 using immediate pre-onset level."""
        a = max(0, k3 - 18)
        pre_seg = ys[a:k3] if k3 > a else ys[:max(k3, 1)]
        lvl = _med(pre_seg)
        sig = 1.4826 * _mad(pre_seg, lvl)
        margin = max(0.05, 0.12 * max(diff, MAG), 1.8 * sig)
        margin = min(margin, 0.4 * max(diff, MAG))
        lo = max(1, k3 - 20)
        hi = min(m - 1, k3 + 6)
        for i in range(lo, hi + 1):
            if yf[i] > lvl + margin:
                nxt = yf[i + 1] if i + 1 < m else yf[i]
                if nxt > lvl + 0.6 * margin:
                    return i
        return k3

    # --- spike evaluation ---
    spike_ok = False
    sp_onset = None
    psf = [0.0] * (m + 1)
    for i, val in enumerate(yf):
        psf[i + 1] = psf[i] + val
    def bump(k1, k2):
        pre_m = psf[k1] / k1
        mid_m = (psf[k2] - psf[k1]) / (k2 - k1)
        tail_m = (psf[m] - psf[k2]) / (m - k2)
        return min(mid_m - pre_m, mid_m - tail_m)
    def _try_spike(k1_sp, k2_sp):
        # confirmed-change pre conditions (soft): >=5 readings spanning >=9d before onset
        if k1_sp < 5 or (ts[k1_sp - 1] - ts[0]) < 9.0:
            return None
        pre_l = seg_med(0, k1_sp)
        mid_l = seg_med(k1_sp, k2_sp)
        tail_l = seg_med(k2_sp, m)
        ds = qdiffs(0, k1_sp, k1_sp, k2_sp)
        elev = _med(ds)
        elev_min = min(ds)
        elev_hi = _quant(ys[k1_sp:k2_sp], 0.8) - _quant(ys[0:k1_sp], 0.8)
        mid_span = ts[k2_sp - 1] - ts[k1_sp]
        post_span = ts[m - 1] - ts[k1_sp]
        post_c = m - k1_sp
        if elev > MAG and elev_min > 0.3 * elev and elev_hi > 0.35 * elev and mid_span >= 1.5 and post_c >= 6 and post_span >= 12.0:
            recov = (mid_l - tail_l) / elev if elev > 0 else 0.0
            # Mann-Whitney z for pre vs mid (rank-based, robust to bimodality)
            pre_vals = ys[0:k1_sp]
            mid_vals = ys[k1_sp:k2_sp]
            n1 = len(pre_vals)
            n2 = len(mid_vals)
            both = sorted([(x, 0) for x in pre_vals] + [(x, 1) for x in mid_vals])
            ranks = [0.0] * len(both)
            i = 0
            while i < len(both):
                j = i
                while j + 1 < len(both) and both[j + 1][0] == both[i][0]:
                    j += 1
                r = 0.5 * (i + j) + 1.0
                for q in range(i, j + 1):
                    ranks[q] = r
                i = j + 1
            r2 = sum(ranks[q] for q in range(len(both)) if both[q][1] == 1)
            U = r2 - n2 * (n2 + 1) / 2.0
            mu = n1 * n2 / 2.0
            sd = math.sqrt(n1 * n2 * (n1 + n2 + 1) / 12.0)
            z = (U - mu) / sd if sd > 0 else 0.0
            cl = z > 2.6 and elev > 0.2
            frac_elev = sum(1 for i in range(k1_sp, k2_sp) if yf[i] > pre_l + 0.5 * elev) / max(k2_sp - k1_sp, 1)
            # recurrence check: spike level should exceed levels seen outside the spike
            outside = yf[0:k1_sp] + yf[k2_sp:m]
            oq90 = _quant(outside, 0.9) if outside else pre_l
            mid_lf = _med(yf[k1_sp:k2_sp])
            recur_ok = (mid_lf - oq90) > max(0.08, 0.22 * elev)
            restart = False
            gap_before = ts[k1_sp] - ts[k1_sp - 1] if k1_sp >= 1 else 0.0
            inact_between = False
            if k1_sp >= 1:
                a0 = shape_idx[k1_sp - 1]
                a1 = shape_idx[k1_sp]
                inact_between = any(i in inactive for i in range(a0 + 1, a1))
            if (gap_before >= 2.5 or inact_between) and mid_span < 8.0:
                pk = max(range(k1_sp, k2_sp), key=lambda i: yf[i])
                if ts[pk] - ts[k1_sp] < 1.0:
                    half = (k1_sp + k2_sp) // 2
                    fh = _med(yf[k1_sp:max(half, k1_sp + 1)])
                    sh = _med(yf[half:k2_sp]) if k2_sp > half else fh
                    if sh < fh - 0.15 * elev:
                        restart = True
            if cl and recov >= 0.58 and (tail_l - pre_l) < 0.42 * elev and frac_elev >= 0.45 and recur_ok and not restart:
                thr = _quant(yf[0:k1_sp], 0.85) + 0.04
                thr = max(thr, pre_l + 0.3 * elev)
                j = k1_sp
                for i in range(max(1, k1_sp - 10), min(m - 1, k1_sp + 8) + 1):
                    if yf[i] > thr:
                        nxt = yf[i + 1] if i + 1 < m else yf[i]
                        if nxt > thr - 0.05:
                            j = i
                            break
                return onset_mid(j)
        return None
    for _score, k1_sp, k2_sp in sp_cands:
        if spike_ok:
            break
        if not (k1_sp >= 4 and k2_sp > k1_sp and (m - k2_sp) >= 3 and (k2_sp - k1_sp) >= 3):
            continue
        bk1, bk2 = k1_sp, k2_sp
        bscore = bump(bk1, bk2)
        for _ in range(2):
            for k1 in range(max(4, bk1 - 6), min(bk2 - 2, bk1 + 7)):
                s = bump(k1, bk2)
                if s > bscore:
                    bscore = s
                    bk1 = k1
            for k2 in range(max(bk1 + 3, bk2 - 6), min(m - 2, bk2 + 7)):
                if ts[k2 - 1] - ts[bk1] < 1.5:
                    continue
                s = bump(bk1, k2)
                if s > bscore:
                    bscore = s
                    bk2 = k2
        # k2 variant by segment cost
        k2c = bk2
        bcost = None
        for k2 in range(bk1 + 3, m - 2):
            if ts[k2 - 1] - ts[bk1] < 1.5:
                continue
            cc = C(bk1, k2) + C(k2, m)
            if bcost is None or cc < bcost:
                bcost = cc
                k2c = k2
        for k1_sp, k2_sp in ((bk1, bk2), (bk1, k2c)):
            if spike_ok:
                break
            onset_try = _try_spike(k1_sp, k2_sp)
            if onset_try is not None:
                spike_ok = True
                sp_onset = onset_try


    # --- step / rise departure ---
    dep_ok = False
    dep_k = -1
    dep_diff = 0.0
    if k_step >= 4:
        cl, diff = clear(0, k_step, k_step, m)
        if cl:
            dep_ok = True
            dep_k = k_step
            dep_diff = diff
    rise_ok = False
    rise_total = 0.0
    if k_rise >= 4 and rise_slope > 0:
        pre_l = seg_med(0, k_rise)
        end_l = seg_med(max(k_rise, m - max(3, m // 8)), m)
        rise_total = end_l - pre_l
        post_span_r = ts[m - 1] - ts[k_rise]
        if rise_total > MAG and rise_slope * post_span_r > MAG:
            cl, _ = clear(0, k_rise, max(k_rise, m - max(3, m // 8)), m)
            if cl:
                rise_ok = True

    if spike_ok:
        return ("spike_recovery", _clamp(sp_onset, t))
    if dep_ok or rise_ok:
        # choose onset index: prefer rise split if rise fits much better
        k = dep_k
        if rise_ok and (not dep_ok or (best_rise is not None and best_step is not None and best_rise < 0.85 * best_step)):
            k = k_rise
        if k < 0:
            k = k_rise if rise_ok else k_step
        if not confirmable(k):
            # try onset-scan splits (scan splits can lag the true onset)
            for k_alt in (rise_seg()[1] if rise_ok else -1, step_seg()[1] if dep_ok else -1):
                if k_alt >= 4 and confirmable(k_alt):
                    cl2, _ = clear(0, k_alt, k_alt, m)
                    if cl2 or rise_ok:
                        k = k_alt
                        break
        if confirmable(k):
            pre_l = seg_med(0, k)
            post_span = ts[m - 1] - ts[k]
            # thirds of post segment by time
            t0p = ts[k]
            L1 = _med([ys[i] for i in range(k, m) if ts[i] < t0p + post_span / 3.0] or ys[k:m])
            L2 = _med([ys[i] for i in range(k, m) if t0p + post_span / 3.0 <= ts[i] < t0p + 2 * post_span / 3.0] or ys[k:m])
            L3 = _med([ys[i] for i in range(k, m) if ts[i] >= t0p + 2 * post_span / 3.0] or ys[k:m])
            slope_post = _theil_sen(ts[k:m], ys[k:m])
            half = [i for i in range(k, m) if ts[i] >= t0p + post_span / 2.0]
            slope_half = _theil_sen([ts[i] for i in half], [ys[i] for i in half]) if len(half) >= 3 else 0.0
            # model comparison on post segment: two-const (step+ramp) vs linear (rise)
            cs2 = None
            for s in range(k + 2, m - 2):
                cc = C(k, s) + C(s, m)
                if cs2 is None or cc < cs2:
                    cs2 = cc
            clin = fit(k, m)[0]
            model_rise = cs2 is not None and clin < 0.9 * cs2 and slope_post > 0 and (L3 - L1) > 0.15
            is_rise = model_rise or ((L3 - L2) > 0.10 and (L3 - L1) > 0.15 and slope_post > 0) or \
                      (slope_half * (post_span / 2.0) > 0.10 and (L3 - L1) > 0.18)
            if is_rise:
                return ("sustained_rise", _clamp(rise_onset_time(), t))
            else:
                diff = seg_diff(0, k, k, m)
                j = step_onset_idx(diff)
                return ("step_stable", _clamp(onset_mid(j), t))
        else:
            # clear departure but not confirmable -> C path below
            pass

    # --- C: tail departure ---
    # scan suffixes for a clear upward departure at the very end
    cands = []
    if k_step >= 4:
        cands.append(k_step)
    for j in range(max(4, m - 12), m - 1):
        if j not in cands:
            cands.append(j)
    best_c = None
    for j in cands:
        if confirmable(j):
            continue
        # C requires the departure to be confined to the very end
        mid_span = ts[m - 1] - 0.5 * (ts[j - 1] + ts[j]) if j >= 1 else ts[m - 1] - ts[j]
        if mid_span >= 7.0 and (m - j) > 5:
            continue
        pre_l = seg_med(0, j)
        tail_l = seg_med(j, m)
        diff = tail_l - pre_l
        if diff <= MAG:
            continue
        elev_idx = [i for i in range(j, m) if yf[i] > pre_l + MAG]
        if len(elev_idx) < 2:
            continue
        # most of the suffix should be elevated (allow one glitch)
        if len(elev_idx) < (m - j) - 1:
            continue
        # tail median should clear the pre upper range
        pre_q90 = _quant(yf[0:j], 0.9)
        if tail_l < pre_q90 + 0.05:
            continue
        if best_c is None or diff > best_c[1]:
            best_c = (j, diff)
    if best_c is not None:
        j, diff = best_c
        pre_l = seg_med(0, j)
        tail_l = seg_med(j, m)
        # return to earlier high regime?
        pre_hi = _quant(ys[0:j], 0.85)
        if tail_l <= pre_hi + 0.05:
            return ("no_change", None)
        # restart transient: begins after a gap/floor and decays
        gap_before = ts[j] - ts[j - 1] if j >= 1 else 0.0
        tail_vals = ys[j:m]
        decays = False
        if len(tail_vals) >= 3:
            last2 = _med(tail_vals[-2:])
            first2 = _med(tail_vals[:2])
            if last2 < pre_l + 0.5 * diff and first2 > last2 + 0.1:
                decays = True
        if gap_before >= 3.0 and decays:
            return ("no_change", None)
        return ("insufficient_data", None)
    return ("no_change", None)

def _clamp(onset, t):
    if onset is None:
        return None
    return min(max(onset, t[0]), t[-1])

def _run_case(path):
    with open(path, "r", encoding="utf-8") as f:
        line = f.readline()
    d = json.loads(line)
    t = [float(x) for x in d["timestamps"]]
    v = [float(x) for x in d["values"]]
    label, onset = classify(t, v)
    if onset is not None:
        onset = round(float(onset), 4)
    return {"label": label, "onset_time": onset}

def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    try:
        names = sorted(os.listdir(in_dir))
    except OSError:
        names = []
    for name in names:
        if not name.endswith(".in"):
            continue
        stem = name[:-3]
        try:
            ans = _run_case(os.path.join(in_dir, name))
        except Exception:
            ans = {"label": "insufficient_data", "onset_time": None}
        with open(os.path.join(out_dir, stem + ".out"), "w", encoding="utf-8") as f:
            f.write(json.dumps(ans, separators=(",", ":")) + "\n")

if __name__ == "__main__":
    main()
