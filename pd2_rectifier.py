#!/usr/bin/env python3
"""
火眼金睛 (Huo Yan Jin Jing) ver. 14 - detection and second-source search. Watches folders for Techimp .pd2
files and extracts the PD pulses. The phase is NOT touched: no frequency
reconstruction, no sync-lock check, no phase rebuild, no phase shift.

For every new .pd2 file that lands in the watch folder, the programme:

  1. Finds the PD pulses, upright or inverted, by either of two tests:
     A) spike pair - a FIRST SHARP SPIKE shaped like a reference spike, followed
        at any distance by a SMALLER SPIKE that stands out from its
        surroundings (pulses that ring on like interference are rejected);
     B) reference match - the 0.8-3.2 us waveform matches a reference waveform.
     References built in: 25 waveforms - B1_083 (gis_B1_waveform), LN75MVA TF1
     (B1-B3) and TF2 (Y1, Y2), TampsAve10 TF4 (B1-B3).
     File names and numbers play no part.
  2. Writes, into the output folder, with every phase exactly as recorded:
        <name>_PD_extracted.pd2     PD pulses only
        <name>_PD_majority.pd2      PD of the majority waveform polarity in each cluster
        <name>_PD_2ndSource.pd2     PD of the opposite waveform polarity inside a cluster
                                    (only written when there are any; see 3.)
        <name>_analysis.png         diagnostic figure (if matplotlib is installed)
     and appends one line per file to rectifier_log.csv.
  3. Majority and second source. The polarity of a PD is that of its WAVEFORM:
     the direction of its FIRST excursion at the trigger, measured from the level
     just before the spike (so a slow wave under the trace does not matter) - not
     the largest lobe, and not the PRPD amplitude, which can show a positive
     pulse as negative. The cycle is split
     into two halves 180 deg apart, half A centred on the densest positive
     waveforms. In each half the more common waveform polarity is the majority
     (PD reverse polarity 180 deg apart, so usually + in A and - in B); its
     cluster runs from the first to the last majority PD of that half.
       PD_majority  = the majority-polarity PD of both halves
       PD_2ndSource = PD of the other polarity lying inside a majority cluster,
                      with a clear first spike (the opposite lobe after it at
                      most 2/3 of its size). Two polarities cannot share one phase
                      cluster, so these point to another PD source.
     Minority-polarity PD outside the clusters, or with an unclear first spike,
     are kept only in PD_extracted.

Waveforms, time stamps, phases and the sync-frequency field are copied
unchanged; only the pulse count and the data-block length are rewritten.
Each file is processed using only its own data.

Usage
-----
    火眼金睛.exe                         opens the application window
    火眼金睛.exe --watch IN --out OUT    runs without a window (logs to OUT/rectifier.log)
    火眼金睛.exe ... --watch2 IN2 --out2 OUT2   also watch a second folder
    火眼金睛.exe ... --once              process what is there, then exit
    火眼金睛.exe ... --refs FOLDER       add extra reference waveforms (optional)

Reference waveforms built in: 25 - gis_B1_waveform (B1_083), LN75MVA_TF1_*, LN75MVA_TF2_*,
TampsAve10_TF4_* (see the references folder).
More can be added from a folder in the window or with --refs (two columns, time
and amplitude, one header line, 500 samples at 10 ns).

From source: Python 3.8+, numpy, matplotlib (optional, figures), tkinter (window).
"""

import argparse
import csv
import hashlib
import json
import logging
import os
import re
import struct
import sys
import time
from datetime import datetime

import numpy as np

# ----------------------------------------------------------------------------
# Rules (same as the manual analysis)
# ----------------------------------------------------------------------------
# PD recognition (either path makes a pulse PD):
#  A) spike pair: a first sharp spike shaped like a reference spike, followed - at any
#     distance - by a smaller spike that stands out from its surroundings
#  B) whole-waveform match: the 0.8-3.2 us waveform correlates with a reference
MAIN_PRE, MAIN_POST = 5, 16     # main-spike template: reference peak -50 ns .. +150 ns
CORE_PRE, CORE_POST = 3, 7      # spike-core template for the second spike: -30 .. +60 ns
TRIGGER_SAMPLE = 100            # instrument trigger position (1 us pre-trigger)
MAIN_SEARCH = 6                 # main peak searched within +/- 60 ns of the trigger
MAIN_NCC_MIN = 0.80             # main spike shape match to any reference spike (|correlation|)
MAIN_SNR_MIN = 5.0              # main spike height (raw) >= 5 x pre-trigger noise rms
SEC_MIN_DELAY = 30              # second spike at least 0.3 us after the main spike, no upper limit
                                # (0.2 us was tried: the extra pulses were mostly not phase-locked)
SEC_NCC_MIN = 0.60              # second spike must be a sharp spike (either polarity)
SEC_SNR_MIN = 3.0               # second spike above noise (high-passed)
SEC_RATIO_MAX = 1.00            # "smaller": the second spike's largest lobe, of either polarity,
                                # is no taller than the main spike (raw waveform)
SEC_STANDOUT = 1.2              # second spike >= 1.2 x anything between it and the main spike and
                                # anything in the 1 us after it (a distinct spike, not a ringing cycle)
SEC_AFTER_SHARE = 1.0           # share of later spikes counted against the second spike (0.85 was tried: more noise)
SEC_BODY = (6, 8)               # samples before/after the second spike that belong to the spike itself
SEC_AFTER = 100                 # look 1 us past the second spike
MAIN_SETTLE = 15                # first 150 ns after the main peak belong to the main spike
RING_WINDOW = (15, 60)          # 0.15-0.6 us after the main spike, second spike left out:
RING_MAX = 0.13                 # quiet: rms <= 0.13 x main spike, or
RING_BG_MAX = 1.5               # noisy background: rms <= 1.5 x pre-trigger noise, accepted only for
RING_BG_MAIN_SNR = 7.0          #   a clear main spike (>= 7 x noise) and a clear, sharp
RING_BG_SEC_SNR = 6.0           #   second spike (>= 6 x noise, shape >= 0.8)
RING_BG_SEC_NCC = 0.80
FULL_WINDOW = (80, 320)         # path B: 0.8-3.2 us compared with each reference ...
FULL_SHIFT = 6                  # ... within +/- 60 ns
FULL_NCC_MIN = 0.70             # ... correlation >= 0.70 (upright or inverted)
HP_SAMPLES = 15                 # high-pass: remove a 150 ns moving average
NOISE_WINDOW = (5, 85)          # pre-trigger samples used for the noise level
MIN_PD_FOR_TI = 4               # minimum PD pulses to try Ti
METHOD_TAG = "|v14"              # stored with processed files; older results are redone
TI_MAX_SD_HZ = 0.01         # Ti accepted if bootstrap sd <= this (when a lock exists)
SEARCH_HALF_BAND_HZ = 0.5   # Ti search band around the instrument's own frequency
JUMP_DEG = 12.0             # phase step between consecutive pulses = sync disturbance
JUMP_CLUSTER_GAP_S = 0.2    # jumps closer than this belong to one event
FREE_RUN_SD_DEG = 0.2       # residual sd below this = free-running (perfectly linear)
MIN_LOCK_PULSES = 3
MIN_LOCK_SPAN_S = 0.3


HDR_LEN = 0x278
OFF_COUNT = 0x160
OFF_BLOCKLEN = 0x274
TRAILER_LEN = 312
TRAILER_SYNC_F = 52
SAMPLES = 500
REC_BYTES = 8 + 8 + 4 * SAMPLES

log = logging.getLogger("pd2_rectifier")


def wrap(x):
    return (np.asarray(x) + 180.0) % 360.0 - 180.0


def circ_mean(deg):
    z = np.exp(1j * np.deg2rad(np.asarray(deg, float))).mean()
    return float(np.angle(z, deg=True) % 360.0)


# ----------------------------------------------------------------------------
# PD2 file I/O
# ----------------------------------------------------------------------------
class PD2Error(Exception):
    pass


def read_pd2(path):
    raw = open(path, "rb").read()
    if len(raw) < HDR_LEN + TRAILER_LEN or b"PD2" not in raw[:64]:
        raise PD2Error("not a Techimp PD2 file or truncated")
    n = struct.unpack("<i", raw[OFF_COUNT:OFF_COUNT + 4])[0]
    blen = struct.unpack("<I", raw[OFF_BLOCKLEN:OFF_BLOCKLEN + 4])[0]
    if n < 0 or blen != n * REC_BYTES:
        raise PD2Error("pulse count %d does not match block length %d" % (n, blen))
    if len(raw) != HDR_LEN + blen + TRAILER_LEN:
        raise PD2Error("file size %d does not match header (still copying?)" % len(raw))
    o = HDR_LEN
    ph = np.frombuffer(raw[o:o + 8 * n], "<f8").copy()
    t = np.frombuffer(raw[o + 8 * n:o + 16 * n], "<f8").copy()
    w = np.frombuffer(raw[o + 16 * n:o + 16 * n + 4 * SAMPLES * n], "<f4").reshape(n, SAMPLES).copy()
    hdr = bytearray(raw[:HDR_LEN])
    tail = bytearray(raw[HDR_LEN + blen:])
    sync_f = struct.unpack("<f", bytes(tail[TRAILER_SYNC_F:TRAILER_SYNC_F + 4]))[0]
    return dict(hdr=hdr, tail=tail, n=n, ph=ph, t=t, w=w, sync_f=sync_f)


def write_pd2(path, d, idx, phase, freq):
    idx = np.asarray(idx, int)
    m = len(idx)
    hdr = bytearray(d["hdr"])
    hdr[OFF_COUNT:OFF_COUNT + 4] = struct.pack("<i", m)
    hdr[OFF_BLOCKLEN:OFF_BLOCKLEN + 4] = struct.pack("<I", m * REC_BYTES)
    tail = bytearray(d["tail"])
    if freq is not None:
        tail[TRAILER_SYNC_F:TRAILER_SYNC_F + 4] = struct.pack("<f", float(freq))
    tmp = path + ".part"
    with open(tmp, "wb") as fh:
        fh.write(bytes(hdr))
        fh.write(phase[idx].astype("<f8").tobytes())
        fh.write(d["t"][idx].astype("<f8").tobytes())
        fh.write(d["w"][idx].astype("<f4").tobytes())
        fh.write(bytes(tail))
    # verify before publishing
    chk = read_pd2(tmp)
    if not (chk["n"] == m and np.array_equal(chk["t"], d["t"][idx])
            and np.array_equal(chk["w"], d["w"][idx]) and np.allclose(chk["ph"], phase[idx])):
        os.remove(tmp)
        raise PD2Error("verification of written file failed: %s" % path)
    os.replace(tmp, path)


# ----------------------------------------------------------------------------
# Analysis
# ----------------------------------------------------------------------------
def load_reference(path):
    rows = []
    with open(path, "r", errors="ignore") as fh:
        for line in fh:
            parts = line.replace(",", "\t").split()
            if len(parts) < 2:
                continue
            try:
                float(parts[0])
                rows.append(float(parts[1]))
            except ValueError:
                continue  # header line
    ref = np.array(rows, np.float32)
    if len(ref) != SAMPLES:
        raise PD2Error("reference %s has %d samples, expected %d" % (path, len(ref), SAMPLES))
    pk = int(np.argmax(np.abs(ref)))
    if pk < MAIN_PRE or pk + MAIN_POST > len(ref):
        raise PD2Error("reference %s: its main spike is too close to the edge" % path)
    return ref


def _highpass(x):
    k = HP_SAMPLES
    c = np.cumsum(np.pad(x, ((0, 0), (k // 2 + 1, k // 2)), mode="edge"), axis=1)
    return x - ((c[:, k:] - c[:, :-k]) / k)[:, :x.shape[1]]


def _unit(v):
    v = np.asarray(v, np.float64)
    v = v - v.mean()
    return v / (np.linalg.norm(v) + 1e-12)


def _as_list(refs):
    if isinstance(refs, np.ndarray) and refs.ndim == 1:
        return [refs]
    return list(refs)


def detect_pd(w, refs, chunk=2000):
    """PD recognition on every pulse against one or more reference waveforms."""
    from numpy.lib.stride_tricks import sliding_window_view as swv
    refs = _as_list(refs)
    mt, ct = [], []
    for ref in refs:
        pk = int(np.argmax(np.abs(ref)))
        sg = np.sign(ref[pk]) or 1.0
        mt.append(_unit(sg * ref[pk - MAIN_PRE:pk + MAIN_POST]))
        ct.append(_unit(sg * ref[pk - CORE_PRE:pk + CORE_POST]))
    mt, ct = np.array(mt), np.array(ct)
    fa, fb = FULL_WINDOW
    full_t = [_unit(ref[fa:fb]) for ref in refs]
    n, L = w.shape
    keys = ["main_ncc", "main_snr", "sec_snr", "sec_ratio", "sec_standout", "sec_ncc", "ring", "ring_bg", "full_ncc"]
    out = {k: np.zeros(n) for k in keys}
    out["pos"] = np.zeros(n, int)
    out["sec_delay"] = np.full(n, np.nan)
    out["full_ref"] = np.zeros(n, int)
    out["main_ref"] = np.zeros(n, int)
    out["sec_ratio_abs"] = np.zeros(n)
    idx = np.arange(L)
    b_pre, b_post = SEC_BODY
    na, nb = NOISE_WINDOW
    for i0 in range(0, n, chunk):
        x = w[i0:i0 + chunk].astype(np.float64)
        m = len(x)
        r = np.arange(m)
        # first sharp spike: best match to any reference spike, either polarity
        best = np.zeros(m)
        bref = np.zeros(m, int)
        pos = np.full(m, TRIGGER_SAMPLE)
        for p in range(TRIGGER_SAMPLE - MAIN_SEARCH, TRIGGER_SAMPLE + MAIN_SEARCH + 1):
            seg = x[:, p - MAIN_PRE:p + MAIN_POST]
            seg = seg - seg.mean(1, keepdims=True)
            c = (seg @ mt.T) / (np.linalg.norm(seg, axis=1)[:, None] + 1e-12)
            ck = np.argmax(np.abs(c), 1)
            cm = c[r, ck]
            u = np.abs(cm) > np.abs(best)
            best[u] = cm[u]
            bref[u] = ck[u]
            pos[u] = p
        sgn = np.where(best < 0, -1.0, 1.0)
        base = np.median(x[:, na:nb], 1)
        noise_raw = x[:, na:nb].std(1) + 1e-12
        win = x[r[:, None], np.clip(pos[:, None] + np.arange(-2, 4)[None, :], 0, L - 1)] - base[:, None]
        main_raw = np.max(win * sgn[:, None], 1)
        h = _highpass(x)
        a = np.abs(h)
        noise_hp = h[:, na:nb].std(1) + 1e-12
        main_hp = a[r, pos] + 1e-12
        # sharp-spike shape at every position, best over the reference spike cores
        nlen = CORE_PRE + CORE_POST
        v = swv(h, nlen, axis=1)
        vm = v - v.mean(2, keepdims=True)
        cc = np.einsum("mkt,ct->mkc", vm, ct) / (np.linalg.norm(vm, axis=2)[:, :, None] + 1e-12)
        nc = np.zeros((m, L))
        nc[:, CORE_PRE:CORE_PRE + v.shape[1]] = np.take_along_axis(cc, np.argmax(np.abs(cc), 2)[:, :, None], 2)[:, :, 0]
        # stand-out of each candidate against what lies between it and the main spike and after it
        masked = np.where(idx[None, :] >= pos[:, None] + MAIN_SETTLE, a, 0.0)
        pref = np.maximum.accumulate(masked, axis=1)
        before = np.zeros((m, L))
        before[:, b_pre:] = pref[:, :L - b_pre]
        ap = np.pad(a, ((0, 0), (0, SEC_AFTER + 1)))
        after = swv(ap, SEC_AFTER - b_post + 1, axis=1).max(2)[:, b_post:b_post + L]
        # a later spike of a burst may be nearly as large as the second spike (SEC_AFTER_SHARE)
        standout = a / np.maximum(np.maximum(before, SEC_AFTER_SHARE * after), 3.0 * noise_hp[:, None])
        local = a >= np.maximum(np.roll(a, 1, 1), np.roll(a, -1, 1))
        ok = ((idx[None, :] >= pos[:, None] + SEC_MIN_DELAY) & (idx[None, :] < L - b_post)
              & local & (np.abs(nc) >= SEC_NCC_MIN))
        score = np.where(ok, standout, 0.0)
        j = np.argmax(score, 1)
        has = score[r, j] > 0
        body = x[r[:, None], np.clip(j[:, None] + np.arange(-b_pre, b_post + 1)[None, :], 0, L - 1)] - base[:, None]
        sec_raw = np.max(body * sgn[:, None], 1)        # lobe in the main spike's polarity
        sec_abs = np.max(np.abs(body), 1)               # largest lobe, either polarity
        # ringing after the main spike, second spike left out
        ri = np.clip(pos[:, None] + np.arange(*RING_WINDOW)[None, :], 0, L - 1)
        keep = ~((ri >= j[:, None] - 8) & (ri <= j[:, None] + 10))
        hv = h[r[:, None], ri]
        ring_rms = np.sqrt((hv ** 2 * keep).sum(1) / np.maximum(keep.sum(1), 1))
        # path B: whole-waveform match to each reference
        fbest = np.zeros(m)
        fref = np.zeros(m, int)
        for k, ft in enumerate(full_t):
            for s_ in range(-FULL_SHIFT, FULL_SHIFT + 1):
                seg = x[:, fa + s_:fb + s_]
                seg = seg - seg.mean(1, keepdims=True)
                c = (seg @ ft) / (np.linalg.norm(seg, axis=1) + 1e-12)
                u = np.abs(c) > np.abs(fbest)
                fbest[u] = c[u]
                fref[u] = k
        sl = slice(i0, i0 + m)
        out["main_ncc"][sl] = best
        out["pos"][sl] = pos
        out["main_snr"][sl] = main_raw / noise_raw
        out["sec_snr"][sl] = np.where(has, a[r, j] / noise_hp, 0.0)
        out["sec_ratio"][sl] = np.where(has, sec_raw / np.maximum(main_raw, 1e-12), 9.0)
        out["sec_ratio_abs"][sl] = np.where(has, sec_abs / np.maximum(main_raw, 1e-12), 9.0)
        out["main_ref"][sl] = bref
        out["sec_standout"][sl] = score[r, j]
        out["sec_ncc"][sl] = nc[r, j]
        out["sec_delay"][sl] = np.where(has, (j - pos) * 0.01, np.nan)
        out["ring"][sl] = ring_rms / main_hp
        out["ring_bg"][sl] = ring_rms / noise_hp
        out["full_ncc"][sl] = fbest
        out["full_ref"][sl] = fref
    quiet = out["ring"] <= RING_MAX
    noisy_ok = ((out["ring_bg"] <= RING_BG_MAX) & (out["main_snr"] >= RING_BG_MAIN_SNR)
                & (out["sec_snr"] >= RING_BG_SEC_SNR) & (np.abs(out["sec_ncc"]) >= RING_BG_SEC_NCC))
    out["by_spike_pair"] = ((np.abs(out["main_ncc"]) >= MAIN_NCC_MIN) & (out["main_snr"] >= MAIN_SNR_MIN)
                            & (out["sec_snr"] >= SEC_SNR_MIN)
                            # the second spike is smaller: in the main spike's polarity (as before), or
                            # in its largest lobe of either polarity (second spike of opposite polarity)
                            & (((out["sec_ratio"] > 0) & (out["sec_ratio"] <= SEC_RATIO_MAX))
                               | (out["sec_ratio_abs"] <= SEC_RATIO_MAX))
                            & (out["sec_standout"] >= SEC_STANDOUT)
                            & (quiet | noisy_ok))
    out["by_reference"] = np.abs(out["full_ncc"]) >= FULL_NCC_MIN
    out["is_pd"] = out["by_spike_pair"] | out["by_reference"]
    # polarity: from the spike-pair match, or from the whole-waveform match when only that path fired
    out["polarity"] = np.where(out["by_spike_pair"], np.sign(out["main_ncc"]), np.sign(out["full_ncc"]))
    out["polarity"][out["polarity"] == 0] = 1
    return out


def coherence(freqs, tt, flip):
    """Phase coherence of pulse times; pulses of inverted shape rotated by 180 deg."""
    out = np.empty(len(freqs))
    off = np.pi * flip
    for i in range(0, len(freqs), 500):
        f = freqs[i:i + 500]
        out[i:i + 500] = np.abs(np.exp(1j * (2 * np.pi * np.outer(f, tt) + off)).mean(1))
    return out


def instrument_frequency(ph, t, sync_f):
    """The instrument's own reference frequency, used only to centre the Ti search."""
    if len(t) > 1:
        dt = np.diff(t)
        close = (dt > 0) & (dt < 2e-3)
        if close.sum() >= 20:
            fl = wrap(np.diff(ph))[close] / (360.0 * dt[close])
            return float(np.median(fl))
    if 1.0 < sync_f < 1000.0:
        return float(sync_f)
    return None


def ti_frequency(tt, flip, centre):
    """Frequency from the times between matched pulses (Ti). Returns (f, sd, coherence)."""
    if centre is None:
        wide = np.arange(20.0, 120.0, 0.002)
        centre = wide[np.argmax(coherence(wide, tt, flip))]
    fs = np.arange(centre - SEARCH_HALF_BAND_HZ, centre + SEARCH_HALF_BAND_HZ, 0.0001)
    c = coherence(fs, tt, flip)
    f = float(fs[np.argmax(c)])
    rng = np.random.default_rng(0)
    near = fs[np.abs(fs - f) < 0.1][::4]
    boot = []
    for _ in range(200):
        i = rng.integers(0, len(tt), len(tt))
        boot.append(near[np.argmax(coherence(near, tt[i], flip[i]))])
    return f, float(np.std(boot)), float(c.max())


def segments(ph, t, f):
    """Split the record at sync disturbances; classify each piece."""
    r = np.mod(ph - 360.0 * f * t, 360.0)
    jumps = np.where(np.abs(wrap(np.diff(r))) > JUMP_DEG)[0]
    events = []
    if len(jumps):
        start = jumps[0]
        prev = jumps[0]
        for j in jumps[1:]:
            if t[j] - t[prev] > JUMP_CLUSTER_GAP_S:
                events.append((start + 1, prev + 1))
                start = j
            prev = j
        events.append((start + 1, prev + 1))
    # events: (first pulse after the last good one, first pulse of the new reference)
    # merge disturbances with no usable stretch of reference between them
    merged = []
    for ev in events:
        if merged:
            gap_a, gap_b = merged[-1][1], ev[0]
            if gap_b - gap_a < MIN_LOCK_PULSES or t[gap_b - 1] - t[gap_a] < MIN_LOCK_SPAN_S:
                merged[-1] = (merged[-1][0], ev[1])
                continue
        merged.append(ev)
    events = merged
    bounds = [0] + [e for ev in events for e in ev] + [len(t)]
    segs = []
    for k in range(0, len(bounds), 2):
        a, b = bounds[k], bounds[k + 1]
        if b - a < 1:
            continue
        seg = dict(a=a, b=b, t0=float(t[a]), t1=float(t[b - 1]), n=b - a, after_event=k > 0)
        if b - a >= 3:
            ru = np.unwrap(np.deg2rad(r[a:b])) * 180.0 / np.pi
            p = np.polyfit(t[a:b], ru, 1)
            seg["slope"] = float(p[0])
            seg["sd"] = float(np.std(ru - np.polyval(p, t[a:b])))
            seg["free_running"] = seg["sd"] < FREE_RUN_SD_DEG if b - a >= 10 else None
        segs.append(seg)
    return r, events, segs


def analyse(d, ref):
    """ref: one reference waveform or a list of them."""
    ph, t, w = d["ph"], d["t"], d["w"]
    n = d["n"]
    res = dict(n=n, notes=[])
    if n == 0:
        res["notes"].append("no pulses in file")
        return res
    det = detect_pd(w, ref)
    c = det["polarity"]
    sel = np.where(det["is_pd"])[0]
    flip = (c[sel] < 0).astype(float)        # inverted pulse = opposite polarity
    peak = np.where(w.max(1) > -w.min(1), w.max(1), w.min(1))
    res.update(ncc=c, sel=sel, peak=peak, det=det)

    f_instr = instrument_frequency(ph, t, d["sync_f"])
    f_ti = sd_ti = coh_ti = None
    if len(sel) >= MIN_PD_FOR_TI:
        f_ti, sd_ti, coh_ti = ti_frequency(t[sel], flip, f_instr)

    # sync structure, judged against the best frequency available so far
    f_probe = f_ti if f_ti is not None else f_instr
    if f_probe is None:
        res["notes"].append("no PD and no usable sync frequency - file left uncorrected")
        res.update(f=None, phase=ph.copy(), mode="uncorrected")
        return res
    r, events, segs = segments(ph, t, f_probe)

    def is_lock(s):
        if s["n"] < MIN_LOCK_PULSES or s["t1"] - s["t0"] < MIN_LOCK_SPAN_S:
            return False
        if s.get("free_running") is False:      # jitter = tracking a real sync signal
            return True
        return s.get("free_running") is None and s["after_event"]   # too few pulses to judge

    locks = [s for s in segs if is_lock(s)]
    lock = max(locks, key=lambda s: s["t1"] - s["t0"]) if locks else None

    f_lock = None
    if lock is not None:
        a, b = lock["a"], lock["b"]
        f_lock = f_probe + lock["slope"] / 360.0 if "slope" in lock else None

    # frequency choice
    if f_ti is not None and (sd_ti <= TI_MAX_SD_HZ or f_lock is None):
        f, f_src = f_ti, "Ti of PD pulses"
        if sd_ti > TI_MAX_SD_HZ:
            res["notes"].append("Ti uncertain (sd %.3f Hz) and no lock to fall back on" % sd_ti)
    elif f_lock is not None:
        f = f_lock
        f_src = "own locked sync (Ti too uncertain)" if f_ti is not None else "own locked sync (no PD)"
    else:
        f, f_src = f_instr, "instrument reference (no PD, no lock)"
        res["notes"].append("no PD and no lock - only drift of the instrument reference removed")

    r = np.mod(ph - 360.0 * f * t, 360.0)
    if lock is not None:
        phi0 = circ_mean(r[lock["a"]:lock["b"]])
        mode = "anchored to own lock"
        dev = float(np.abs(wrap(r[lock["a"]:lock["b"]] - phi0)).max())
    else:
        phi0 = circ_mean(r)
        mode = "never locked - own free-running reference, drift removed"
        dev = None
        res["notes"].append("absolute phase unknown (no lock in file)")
    phase = np.mod(360.0 * f * t + phi0, 360.0)
    write_f = f
    if lock is not None and lock["a"] == 0 and lock["b"] >= n and not events:
        # locked to the sync for the whole file, never lost: nothing to rectify - the phase and the
        # sync-frequency field are kept exactly as recorded (no shift, no re-timing)
        phase = np.mod(ph, 360.0)
        mode = "locked throughout - phase kept as recorded"
        dev = 0.0
        write_f = None

    # free-running period at the start
    pre = segs[0] if segs else None
    f_free = f + pre["slope"] / 360.0 if pre is not None and "slope" in pre else None
    losses = [(float(t[a - 1]), float(t[min(b, n - 1)])) for a, b in events]

    pos_idx = sel[peak[sel] > 0]
    neg_idx = sel[peak[sel] < 0]
    res.update(f=f, write_f=write_f, f_src=f_src, f_ti=f_ti, sd_ti=sd_ti, coh_ti=coh_ti, f_lock=f_lock, f_instr=f_instr,
               f_free=f_free, phi0=phi0, phase=phase, mode=mode, losses=losses, lock=lock,
               resid=r, lock_dev=dev, n_pos=len(pos_idx), n_neg=len(neg_idx),
               cl_pos=circ_mean(phase[pos_idx]) if len(pos_idx) else None,
               cl_neg=circ_mean(phase[neg_idx]) if len(neg_idx) else None,
               sec_delay_us=float(np.nanmedian(det["sec_delay"][sel])) if len(sel) and np.isfinite(det["sec_delay"][sel]).any() else None,
               n_spike_pair=int(det["by_spike_pair"][sel].sum()), n_reference=int(det["by_reference"][sel].sum()))
    return res


def detect_only(d, ref):
    """Step 1 only: find the PD pulses. The recorded phase is kept as it is."""
    ph, w, n = d["ph"], d["w"], d["n"]
    res = dict(n=n, notes=[], phase=np.mod(ph, 360.0), mode="phase as recorded")
    if n == 0:
        res["notes"].append("no pulses in file")
        res.update(sel=np.zeros(0, int), peak=np.zeros(0))
        return res
    det = detect_pd(w, ref)
    sel = np.where(det["is_pd"])[0]
    peak = np.where(w.max(1) > -w.min(1), w.max(1), w.min(1))
    pos_idx = sel[peak[sel] > 0]
    neg_idx = sel[peak[sel] < 0]
    phase = res["phase"]
    res.update(det=det, sel=sel, peak=peak, n_pos=len(pos_idx), n_neg=len(neg_idx),
               cl_pos=circ_mean(phase[pos_idx]) if len(pos_idx) else None,
               cl_neg=circ_mean(phase[neg_idx]) if len(neg_idx) else None,
               sec_delay_us=float(np.nanmedian(det["sec_delay"][sel])) if len(sel) and np.isfinite(det["sec_delay"][sel]).any() else None,
               n_spike_pair=int(det["by_spike_pair"][sel].sum()), n_reference=int(det["by_reference"][sel].sum()))
    return res


SRC_LOBE_MAX = 0.67     # 2nd source: opposite lobe after the first spike at most 2/3 of it
POL_BASE_FROM, POL_BASE_TO = 75, 88   # zero line: level just before the spike (0.75-0.87 us)
POL_WIN_FROM, POL_WIN_TO = 88, 107    # first spike searched in 0.88-1.06 us (a pulse can start up to
                                      # ~0.1 us before the trigger at 1.0 us)
POL_FIRST_SHARE = 0.5                 # first sample reaching half the largest excursion sets the polarity,
POL_NOISE_K = 4.0                     # ... and standing out of the background: at least 4 x its noise
POL_NOISE_FROM, POL_NOISE_TO = 20, 88 # background noise (robust sd) measured in 0.2-0.87 us
SRC_DENSE_DEG = 20.0    # neighbourhood for finding the densest positive waveforms
SRC_CENTRE_DEG = 45.0   # positive PD this close to the densest point set the centre of half A


def _ang_dist(a, b):
    return np.abs((np.asarray(a, float) - b + 180.0) % 360.0 - 180.0)


def _circ_centre(x):
    return float(np.mod(np.degrees(np.angle(np.exp(1j * np.radians(x)).mean())), 360.0))


def waveform_polarity(w):
    """Polarity of each pulse's FIRST excursion at the trigger, and the opposite lobe after it.

    The zero line is the level just before the spike (median of 0.75-0.87 us), so a slow wave or an
    earlier pulse under the trace does not tilt it. In 0.88-1.06 us the first sample that reaches half
    of the largest excursion gives the polarity - the first spike, not the largest lobe (a sharp
    spike followed by a deeper swing of the other sign keeps the spike's polarity). That sample must
    also stand out of the background noise (POL_NOISE_K x its robust sd), so a ripple of a noisy
    background just before the spike is not taken for it; if nothing does, the largest excursion
    decides.
    Returns (sign, opposite lobe after the first spike as a fraction of it)."""
    x = w.astype(float)
    base = np.median(x[:, POL_BASE_FROM:POL_BASE_TO], 1, keepdims=True)
    f = x[:, POL_WIN_FROM:POL_WIN_TO] - base
    a = np.abs(f)
    am = a.max(1)
    pre = x[:, POL_NOISE_FROM:POL_NOISE_TO]
    noise = 1.4826 * np.median(np.abs(pre - np.median(pre, 1, keepdims=True)), 1)
    thr = np.minimum(np.maximum(POL_FIRST_SHARE * am, POL_NOISE_K * noise), am)
    first = np.argmax(a >= thr[:, None], 1)
    r = np.arange(len(w))
    sgn = np.sign(f[r, first])
    later = np.arange(f.shape[1])[None, :] >= first[:, None]
    peak = np.where(later, f * sgn[:, None], -np.inf).max(1)          # height of that first excursion
    opp = np.maximum(np.where(later, -f * sgn[:, None], 0.0).max(1), 0.0)
    return sgn, opp / np.maximum(peak, 1e-12)


def second_source(res, w):
    """Majority / second-source split of the PD by waveform polarity (see 3. above)."""
    sel = np.asarray(res["sel"])
    out = dict(majority=[], second=[], halves=[])
    if len(sel) == 0:
        return out
    phase = np.mod(res["phase"][sel], 360.0)
    pol, lobe = waveform_polarity(w[sel])
    pos = phase[pol > 0] if (pol > 0).any() else phase
    cnt = np.array([(_ang_dist(pos, x) <= SRC_DENSE_DEG).sum() for x in pos])
    c = _circ_centre(pos[_ang_dist(pos, pos[int(np.argmax(cnt))]) <= SRC_CENTRE_DEG])
    in_a = _ang_dist(phase, c) <= 90.0
    maj = np.zeros(len(sel), bool)
    sec = np.zeros(len(sel), bool)
    for name, m in (("A", in_a), ("B", ~in_a)):
        if not m.any():
            continue
        mp = 1.0 if (pol[m] > 0).sum() >= (pol[m] < 0).sum() else -1.0
        mm = m & (pol == mp)
        maj |= mm
        h = dict(half=name, pol=int(mp), n_major=int(mm.sum()), n_minor=int((m & (pol == -mp)).sum()), n_second=0,
                 range=None)
        if mm.any():
            cc = _circ_centre(phase[mm])
            off = (phase[mm] - cc + 180.0) % 360.0 - 180.0
            lo, hi = float(off.min()), float(off.max())
            o = (phase - cc + 180.0) % 360.0 - 180.0
            s = m & (pol == -mp) & (o >= lo) & (o <= hi) & (lobe <= SRC_LOBE_MAX)
            sec |= s
            h.update(n_second=int(s.sum()), range=(float(np.mod(cc + lo, 360.0)), float(np.mod(cc + hi, 360.0))))
        out["halves"].append(h)
    out["majority"] = sel[maj].tolist()
    out["second"] = sel[sec].tolist()
    out["polarity"] = dict(zip(sel.tolist(), pol.tolist()))
    return out


def _fmt_range(r):
    return "-" if r is None else "%.0f-%.0f" % r


# ----------------------------------------------------------------------------
# Figure
# ----------------------------------------------------------------------------
def make_figure(path, name, d, res, ref):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.colors import LogNorm
    except Exception:
        return False
    t, w = d["t"], d["w"]
    sel, peak, phase = res["sel"], res["peak"] * 1e3, res["phase"]
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.2))
    ax = [None, ax[0], ax[1]]
    a = ax[1]
    if len(t) > 200:
        a.hist2d(phase, peak, bins=[180, 120], cmap="Greys", norm=LogNorm())
    src = res.get("src") or {}
    wp = src.get("polarity") or {}
    pol = np.array([wp.get(int(k), np.sign(peak[k])) for k in sel]) if len(sel) else np.zeros(0)
    p = sel[pol > 0]
    q = sel[pol < 0]
    a.scatter(phase[p], peak[p], s=14, color="#d62728", label="positive waveform (%d)" % len(p))
    a.scatter(phase[q], peak[q], s=14, color="#1f77b4", label="negative waveform (%d)" % len(q))
    sec = np.array(src.get("second", []), int)
    if len(sec):
        a.scatter(phase[sec], peak[sec], s=60, facecolors="none", edgecolors="k", lw=1.2, zorder=5,
                  label="2nd source (%d)" % len(sec))
    for h in src.get("halves", []):
        if h["range"] is None:
            continue
        s0, s1 = h["range"]
        for x0, x1 in ([(s0, s1)] if s1 >= s0 else [(s0, 360), (0, s1)]):
            a.axvspan(x0, x1, color="#d62728" if h["pol"] > 0 else "#1f77b4", alpha=.07)
    a.set_xlim(0, 360)
    a.set_xticks(range(0, 361, 45))
    a.set_xlabel("phase [deg] (as recorded)")
    a.set_ylabel("peak [mV]")
    a.set_title("%s PRPD of the PD (phase as recorded; colour = waveform polarity)" % name, fontsize=9)
    if a.get_legend_handles_labels()[1]:
        a.legend(fontsize=7)
    a = ax[2]
    x = np.arange(SAMPLES) * 0.01
    for i in p:
        a.plot(x, w[i] * 1e3, color="#d62728", lw=.4, alpha=.4)
    for i in q:
        a.plot(x, w[i] * 1e3, color="#1f77b4", lw=.4, alpha=.4)
    if ref is not None:
        r0 = _as_list(ref)[0]
        a.plot(x, r0 * 1e3, "k", lw=1.1, label="reference")
    else:
        a.text(0.5, 0.5, "no reference waveform for this sensor", ha="center", transform=a.transAxes)
    a.set_xlabel("time [us]")
    a.set_ylabel("mV")
    a.set_title("%s extracted waveforms" % name, fontsize=9)
    if a.get_legend_handles_labels()[1]:
        a.legend(fontsize=7)
    plt.tight_layout()
    plt.savefig(path, dpi=90)
    plt.close(fig)
    return True


# ----------------------------------------------------------------------------
# File handling
# ----------------------------------------------------------------------------
# Built-in references: every .txt in the "references" folder bundled with the app
# (gis_B1_waveform = B1_083, LN75MVA TF1/TF2, TampsAve10 TF4). Extra ones can be added.


LOG_FIELDS = ["processed_at", "file", "references", "pulses", "status", "phase_mode", "extracted",
              "majority", "second_source", "clusters", "extracted_pos", "extracted_neg", "pd_by_spike_pair", "pd_by_reference_match",
              "pos_cluster_deg", "neg_cluster_deg", "second_spike_delay_us",
              "sync_field", "notes"]


def fmt(v, nd=4):
    if v is None:
        return ""
    if isinstance(v, float):
        return ("%." + str(nd) + "f") % v
    return str(v)


def process_file(src, out_dir, ref_paths, make_fig=True):
    base = os.path.basename(src)
    name = os.path.splitext(base)[0]
    row = dict(processed_at=datetime.now().isoformat(timespec="seconds"), file=base)
    ref_paths = [ref_paths] if isinstance(ref_paths, str) else list(ref_paths)
    ref = [load_reference(p) for p in ref_paths]
    d = read_pd2(src)
    res = detect_only(d, ref)
    row.update(references=" ".join(os.path.splitext(os.path.basename(p))[0] for p in ref_paths), pulses=d["n"],
               sync_field=fmt(float(d["sync_f"]), 6))
    row["_state"] = METHOD_TAG
    if d["n"] == 0:
        row.update(status="skipped", notes="; ".join(res["notes"]))
        row["_state"] = METHOD_TAG + "|skipped"
        return row
    written = []
    p = os.path.join(out_dir, name + "_PD_extracted.pd2")
    if len(res["sel"]):
        write_pd2(p, d, res["sel"], res["phase"], None)
        written.append(p)
    else:
        res["notes"].append("no PD pulses found - no extracted file")
        if os.path.exists(p):
            os.remove(p)
    for tag in ("_positive_pair.pd2", "_negative_pair.pd2", "_opposite_polarity.pd2"):
        p = os.path.join(out_dir, name + tag)
        if os.path.exists(p):
            os.remove(p)       # written by an earlier version for the same file; ver. 11 makes none
    src = dict(majority=[], second=[], halves=[])
    try:
        src = second_source(res, d["w"])
    except Exception as err:   # must not stop the extraction
        res["notes"].append("second-source search failed (%s)" % err)
    res["src"] = src
    for key, tag in (("majority", "_PD_majority.pd2"), ("second", "_PD_2ndSource.pd2")):
        p = os.path.join(out_dir, name + tag)
        if src[key]:
            write_pd2(p, d, np.array(sorted(src[key])), res["phase"], None)
            written.append(p)
        elif os.path.exists(p):
            os.remove(p)       # left over from an earlier run of the same file
    if make_fig:
        try:
            make_figure(os.path.join(out_dir, name + "_analysis.png"), name, d, res, ref)
        except Exception as err:  # a figure problem must not stop the rectification
            res["notes"].append("figure not written (%s)" % err)
            try:
                import matplotlib.pyplot as plt
                plt.close("all")
            except Exception:
                pass
    row.update(status="ok", phase_mode=res["mode"],
               extracted=len(res["sel"]), extracted_pos=res["n_pos"], extracted_neg=res["n_neg"],
               pos_cluster_deg=fmt(res["cl_pos"], 0), neg_cluster_deg=fmt(res["cl_neg"], 0),
               second_spike_delay_us=fmt(res["sec_delay_us"], 2), pd_by_spike_pair=res["n_spike_pair"],
               pd_by_reference_match=res["n_reference"],
               majority=len(src["majority"]), second_source=len(src["second"]),
               clusters=" ".join("%s:%s%s" % (h["half"], "+" if h["pol"] > 0 else "-", _fmt_range(h["range"]))
                                 for h in src["halves"]),
               notes="; ".join(res["notes"]))
    if src["halves"]:
        n_pd = len(res["sel"])
        lines = []
        for h in src["halves"]:
            lines.append("cluster %s %s deg: majority %s %d, other polarity %d, of which 2nd source %d" % (
                h["half"], _fmt_range(h["range"]), "positive" if h["pol"] > 0 else "negative", h["n_major"],
                h["n_minor"], h["n_second"]))
        lines.append("PD_majority %d of %d PD -> %s_PD_majority.pd2" % (len(src["majority"]), n_pd, name))
        if src["second"]:
            pol = src["polarity"]
            lines.append("PD_2ndSource %d PD -> %s_PD_2ndSource.pd2 (PD %s)" % (
                len(src["second"]), name, " ".join("%d" % (res["sel"].tolist().index(k) + 1) for k in
                                                   sorted(src["second"])[:40]) + (" ..." if len(src["second"]) > 40 else "")))
        else:
            lines.append("PD_2ndSource: none - no opposite-polarity waveforms inside the clusters")
        row["_src"] = lines
    return row


def _retry(action, what, tries=8):
    """Run action(), retrying when Windows reports the file as in use (Dropbox, OneDrive, antivirus or an
    open Excel window hold files briefly while syncing or scanning). Waits up to ~13 s in total."""
    delay = 0.1
    for i in range(tries):
        try:
            return action()
        except OSError:
            if i == tries - 1:
                raise
            time.sleep(delay)
            delay = min(delay * 2, 4.0)


def append_log(out_dir, row):
    _retry(lambda: _append_log(out_dir, row), "rectifier_log.csv")


def _append_log(out_dir, row):
    path = os.path.join(out_dir, "rectifier_log.csv")
    new = not os.path.exists(path)
    if not new:        # a log from an older version has other columns: keep it aside, start a new one
        try:
            with open(path, newline="") as fh:
                head = next(csv.reader(fh), [])
        except Exception:
            head = LOG_FIELDS
        if head != LOG_FIELDS:
            old = os.path.join(out_dir, "rectifier_log_%s.csv" % datetime.now().strftime("%Y%m%d_%H%M%S"))
            try:
                os.replace(path, old)
                new = True
            except OSError:
                pass
    with open(path, "a", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=LOG_FIELDS, extrasaction="ignore")
        if new:
            wr.writeheader()
        wr.writerow({k: row.get(k, "") for k in LOG_FIELDS})


def load_state(out_dir):
    p = os.path.join(out_dir, ".rectifier_state.json")
    try:
        return json.load(open(p))
    except Exception:
        return {}


def save_state(out_dir, state):
    p = os.path.join(out_dir, ".rectifier_state.json")
    tmp = p + ".tmp"

    def write():
        with open(tmp, "w") as fh:
            json.dump(state, fh, indent=1)
        os.replace(tmp, p)
    _retry(write, ".rectifier_state.json")


UNSAVED = set()   # output folders whose state could not be written yet (retried on every pass)
FAILED = {}   # files that failed in this run (retried after a restart or when they change)


def already_done(e, sig, state, out_dir):
    """Processed before with this method and its output is still there."""
    v = state.get(e)
    if v == sig + METHOD_TAG + "|skipped":
        return True
    if v != sig + METHOD_TAG:
        return False          # new, changed, or done with an older method -> (re)process
    name = os.path.splitext(e)[0]
    return os.path.exists(os.path.join(out_dir, name + "_sync_corrected.pd2"))


def scan(watch, out_dir, ref_path, state, pending, make_fig, settle_s):
    """One pass over the watch folder. A file is processed once its size and
    modification time have not changed for settle_s seconds."""
    now = time.time()
    if out_dir in UNSAVED:
        try:
            save_state(out_dir, state)
            UNSAVED.discard(out_dir)
            log.info("  .rectifier_state.json updated")
        except OSError:
            pass
    try:
        entries = sorted(e for e in os.listdir(watch) if e.lower().endswith(".pd2"))
    except FileNotFoundError:
        log.error("watch folder %s not found", watch)
        return
    for e in entries:
        src = os.path.join(watch, e)
        try:
            st = os.stat(src)
        except OSError:
            continue
        sig = "%d:%d" % (st.st_size, int(st.st_mtime))
        if already_done(e, sig, state, out_dir) or FAILED.get(src) == sig:
            continue
        first_seen = pending.get(e)
        if first_seen is None or first_seen[0] != sig:
            pending[e] = (sig, now)
            if settle_s > 0:
                continue
        elif now - first_seen[1] < settle_s:
            continue
        try:
            log.info("processing %s", e)
            row = process_file(src, out_dir, ref_path, make_fig)
            if row.get("status") == "skipped":
                log.info("  %s: skipped (%s)", e, row.get("notes", ""))
            else:
                log.info("  %s: %s pulses, PD found %s (+%s / -%s), %s", e, row.get("pulses"),
                         row.get("extracted", 0), row.get("extracted_pos", 0), row.get("extracted_neg", 0),
                         row.get("phase_mode", ""))
                for line in row.get("_src", []):
                    log.info("  %s: %s", e, line)
        except PD2Error as err:
            if "still copying" in str(err):
                pending[e] = (sig, now)
                continue
            log.error("  %s: %s", e, err)
            row = dict(processed_at=datetime.now().isoformat(timespec="seconds"), file=e, status="error",
                       notes=str(err))
        except Exception as err:  # keep the watcher alive
            log.exception("  %s: unexpected error", e)
            row = dict(processed_at=datetime.now().isoformat(timespec="seconds"), file=e, status="error",
                       notes=repr(err))
        try:
            append_log(out_dir, row)
        except OSError as err:
            log.warning("  %s: could not add the line to rectifier_log.csv (%s) - the file may be open in Excel "
                        "or held by Dropbox; the outputs are written", e, err)
        pending.pop(e, None)
        if row.get("status") == "error":
            FAILED[src] = sig        # not remembered: retried after a restart
            continue
        FAILED.pop(src, None)
        state[e] = sig + row.get("_state", "")
        try:
            save_state(out_dir, state)
            UNSAVED.discard(out_dir)
        except OSError as err:   # remembered in memory; written on the next pass
            UNSAVED.add(out_dir)
            log.warning("  could not update .rectifier_state.json (%s) - will try again shortly", err)


# ----------------------------------------------------------------------------
# Application: folders, settings, watcher thread
# ----------------------------------------------------------------------------
APP_NAME = "火眼金睛 ver. 14"
FROZEN = getattr(sys, "frozen", False)


def app_dir():
    """Folder of the .exe (frozen) or of this script."""
    return os.path.dirname(sys.executable if FROZEN else os.path.abspath(__file__))


def reference_set(extra=None):
    """All reference waveforms: the built-in ones plus every .txt in the extra folder (or one extra file).
    A file in the extra folder replaces a built-in one of the same name."""
    found = {}
    for d in (os.path.join(getattr(sys, "_MEIPASS", app_dir()), "references"), os.path.join(app_dir(), "references")):
        if os.path.isdir(d):
            for f in sorted(os.listdir(d)):
                if f.lower().endswith(".txt"):
                    found.setdefault(f.lower(), os.path.join(d, f))
    if extra:
        if os.path.isdir(extra):
            for f in sorted(os.listdir(extra)):
                if f.lower().endswith(".txt"):
                    found[f.lower()] = os.path.join(extra, f)
        elif os.path.isfile(extra):
            found[os.path.basename(extra).lower()] = extra
        else:
            log.warning("extra references %s not found - using the built-in references only", extra)
    if not found:
        raise PD2Error("no reference waveforms found")
    first = "gis_b1_waveform.txt"     # the general reference first (used for the figure overlay)
    paths, seen = [], set()
    for k in sorted(found, key=lambda k: (k != first, k)):
        try:     # the same waveform under two names is used once
            h = hashlib.md5(load_reference(found[k]).tobytes()).hexdigest()
        except Exception:
            h = k
        if h not in seen:
            seen.add(h)
            paths.append(found[k])
    return paths


def settings_path():
    base = os.environ.get("APPDATA") or os.path.expanduser("~")
    d = os.path.join(base, "PD2Rectifier")
    os.makedirs(d, exist_ok=True)
    return os.path.join(d, "settings.json")


def load_settings():
    try:
        return json.load(open(settings_path()))
    except Exception:
        return {}


def save_settings(s):
    try:
        json.dump(s, open(settings_path(), "w"), indent=1)
    except Exception:
        pass


_CURRENT_PAIR = {"idx": None}        # which incoming->output pair is being worked on (for the logs)


class _PairTag(logging.Filter):
    """Tags each log record with the pair being processed ([1], [2])."""
    def filter(self, record):
        k = _CURRENT_PAIR["idx"]
        record.pair_idx = k
        record.pair = "" if k is None else "[%d] " % (k + 1)
        return True


class _OnlyPair(logging.Filter):
    """Lets a pair's own rectifier.log receive only that pair's messages (and general ones)."""
    def __init__(self, k):
        super().__init__()
        self.k = k

    def filter(self, record):
        return getattr(record, "pair_idx", None) in (None, self.k)


def setup_logging(out_dirs, extra_handler=None):
    """out_dirs: one output folder or a list of them (one rectifier.log in each)."""
    out_dirs = [out_dirs] if isinstance(out_dirs, str) else list(out_dirs)
    for h in list(log.handlers):
        log.removeHandler(h)
        h.close()
    for f in list(log.filters):
        log.removeFilter(f)
    log.setLevel(logging.INFO)
    log.propagate = False
    log.addFilter(_PairTag())
    fmt_ = logging.Formatter("%(asctime)s %(pair)s%(message)s", "%Y-%m-%d %H:%M:%S")
    hs = []
    for k, o in enumerate(out_dirs):
        fh = logging.FileHandler(os.path.join(o, "rectifier.log"), encoding="utf-8")
        if len(out_dirs) > 1:
            fh.addFilter(_OnlyPair(k))
        hs.append(fh)
    if sys.stdout is not None:
        hs.append(logging.StreamHandler(sys.stdout))
    if extra_handler is not None:
        hs.append(extra_handler)
    for h in hs:
        h.setFormatter(fmt_)
        log.addHandler(h)


def check_pairs(pairs):
    """pairs: list of (incoming, output). Returns an error message, or None if usable."""
    if not pairs:
        return "no incoming/output folders given"
    ins = [os.path.normcase(os.path.abspath(w)) for w, _ in pairs]
    outs = [os.path.normcase(os.path.abspath(o)) for _, o in pairs]
    for k, (w, o) in enumerate(pairs):
        if not os.path.isdir(w):
            return "incoming folder %d does not exist: %s" % (k + 1, w)
    if len(set(ins)) < len(ins):
        return "the two incoming folders must be different"
    if len(set(outs)) < len(outs):
        return "the two output folders must be different"
    for o in outs:
        if o in ins:
            return "an output folder cannot also be an incoming folder"
    return None


def watch_loop(pairs, ref_paths, stop_event, make_fig=True, interval=5.0, settle=3.0, reprocess=False, once=False):
    """Watch every (incoming, output) pair until stop_event is set (or one pass if once=True).
    Each pair is independent: its own output folder, state, rectifier_log.csv and rectifier.log."""
    import threading  # noqa: F401  (stop_event is a threading.Event)
    err = check_pairs(pairs)
    if err:
        log.error(err)
        return 2
    for rp in ref_paths:
        try:
            load_reference(rp)
        except Exception as e_:
            log.error("cannot use reference %s: %s", rp, e_)
            return 2
    slots = []
    for k, (w, o) in enumerate(pairs):
        os.makedirs(o, exist_ok=True)
        slots.append(dict(watch=w, out=o, state={} if reprocess else load_state(o), pending={}))
        _CURRENT_PAIR["idx"] = k
        log.info("watching %s -> %s", w, o)
    _CURRENT_PAIR["idx"] = None
    log.info("references: %s", ", ".join(os.path.splitext(os.path.basename(p))[0] for p in ref_paths))
    try:
        while True:
            for k, sl in enumerate(slots):
                if stop_event.is_set():
                    break
                _CURRENT_PAIR["idx"] = k
                try:
                    scan(sl["watch"], sl["out"], ref_paths, sl["state"], sl["pending"], make_fig,
                         0 if once else settle)
                except Exception:   # never let one problem end the watching
                    log.exception("unexpected problem while scanning %s - watching continues", sl["watch"])
            _CURRENT_PAIR["idx"] = None
            if once or stop_event.is_set():
                break
            stop_event.wait(interval)
    finally:
        _CURRENT_PAIR["idx"] = None
    if not once:
        log.info("stopped")
    return 0


def main(argv=None):
    import threading
    ap = argparse.ArgumentParser(description="Watch one or two folders and rectify Techimp .pd2 files. "
                                             "Run without arguments to open the application window.")
    ap.add_argument("--watch", required=True, help="incoming folder 1 (where new .pd2 files arrive)")
    ap.add_argument("--out", required=True, help="output folder 1 for rectified files (created if missing)")
    ap.add_argument("--watch2", default=None, help="incoming folder 2 (optional)")
    ap.add_argument("--out2", default=None, help="output folder 2 (needed with --watch2)")
    ap.add_argument("--refs", default=None, help="extra folder of reference waveforms (.txt), or one file; "
                                                 "added to the 25 built-in references")
    ap.add_argument("--once", action="store_true", help="process the files present now, then exit")
    ap.add_argument("--interval", type=float, default=5.0, help="seconds between folder scans (default 5)")
    ap.add_argument("--settle", type=float, default=3.0,
                    help="seconds a file must stay unchanged before it is processed (default 3)")
    ap.add_argument("--no-figures", action="store_true", help="do not write _analysis.png figures")
    ap.add_argument("--reprocess", action="store_true", help="forget earlier runs and process every file again")
    a = ap.parse_args(argv)
    if bool(a.watch2) != bool(a.out2):
        ap.error("--watch2 and --out2 must be given together")
    pairs = [(a.watch, a.out)] + ([(a.watch2, a.out2)] if a.watch2 else [])
    for _, o in pairs:
        os.makedirs(o, exist_ok=True)
    setup_logging([o for _, o in pairs])
    stop = threading.Event()
    try:
        return watch_loop(pairs, reference_set(a.refs), stop, not a.no_figures, a.interval, a.settle,
                          a.reprocess, a.once)
    except KeyboardInterrupt:
        stop.set()
        log.info("stopped")
        return 0


# ----------------------------------------------------------------------------
# Window
# ----------------------------------------------------------------------------
def gui(selftest=False):
    import queue
    import threading
    import tkinter as tk
    from tkinter import filedialog, messagebox
    from tkinter.scrolledtext import ScrolledText

    settings = load_settings()
    q = queue.Queue()

    class QueueHandler(logging.Handler):
        def emit(self, record):
            q.put(self.format(record))

    root = tk.Tk()
    root.title(APP_NAME)
    root.geometry("900x600")
    root.minsize(640, 380)

    watch_var = tk.StringVar(value=settings.get("watch", ""))
    out_var = tk.StringVar(value=settings.get("out", ""))
    watch2_var = tk.StringVar(value=settings.get("watch2", ""))
    out2_var = tk.StringVar(value=settings.get("out2", ""))
    ref_var = tk.StringVar(value=settings.get("refs", ""))
    fig_var = tk.BooleanVar(value=settings.get("figures", True))
    auto_var = tk.BooleanVar(value=settings.get("autostart", False))
    status_var = tk.StringVar(value="Stopped")
    worker = {"thread": None, "stop": None}

    def _thread_error(args):   # an error that ends the watcher is written to rectifier.log, not lost
        log.error("watching ended by an error", exc_info=(args.exc_type, args.exc_value, args.exc_traceback))
    threading.excepthook = _thread_error

    frm = tk.Frame(root, padx=10, pady=8)
    frm.pack(fill="x")

    def folder_row(r, label, var, hint, pick_file=False):
        tk.Label(frm, text=label, anchor="w", width=18).grid(row=r, column=0, sticky="w", pady=3)
        e = tk.Entry(frm, textvariable=var)
        e.grid(row=r, column=1, sticky="ew", padx=4)

        def browse():
            start_dir = var.get() if var.get() and os.path.isdir(var.get()) else os.path.expanduser("~")
            if pick_file:
                d = filedialog.askopenfilename(title=hint, filetypes=[("Waveform text", "*.txt"), ("All files", "*.*")])
            else:
                d = filedialog.askdirectory(title=hint, initialdir=start_dir)
            if d:
                var.set(os.path.normpath(d))
        tk.Button(frm, text="Browse…", command=browse, width=10).grid(row=r, column=2)
        return e

    folder_row(0, "Incoming folder 1", watch_var, "Folder 1 where new .pd2 files arrive")
    folder_row(1, "Output folder 1", out_var, "Folder for rectified files from incoming folder 1")
    tk.Frame(frm, height=6).grid(row=2, column=0)
    folder_row(3, "Incoming folder 2", watch2_var, "Folder 2 where new .pd2 files arrive (optional)")
    folder_row(4, "Output folder 2", out2_var, "Folder for rectified files from incoming folder 2")
    tk.Label(frm, text="(optional – leave both empty to watch only folder 1)", fg="#666", anchor="w").grid(
        row=5, column=1, sticky="w", padx=4)
    tk.Frame(frm, height=6).grid(row=6, column=0)
    folder_row(7, "Extra references", ref_var, "Optional folder of extra reference waveforms (.txt)")
    frm.columnconfigure(1, weight=1)
    tk.Label(frm, text="(optional – 25 built in: B1_083, LN75MVA TF1/TF2, TampsAve10; any .txt waveform in this folder is added)",
             fg="#666", anchor="w").grid(row=8, column=1, sticky="w", padx=4)

    bar = tk.Frame(root, padx=10)
    bar.pack(fill="x")
    start_btn = tk.Button(bar, text="Start watching", width=16)
    stop_btn = tk.Button(bar, text="Stop", width=10, state="disabled")
    open_btn = tk.Button(bar, text="Open output 1", width=13)
    open2_btn = tk.Button(bar, text="Open output 2", width=13)
    start_btn.pack(side="left")
    stop_btn.pack(side="left", padx=6)
    open_btn.pack(side="left")
    open2_btn.pack(side="left", padx=(6, 0))
    tk.Checkbutton(bar, text="Make analysis figures", variable=fig_var).pack(side="left", padx=12)
    tk.Checkbutton(bar, text="Start watching when opened", variable=auto_var).pack(side="left")
    tk.Label(bar, textvariable=status_var, fg="#0a6", anchor="e").pack(side="right")

    txt = ScrolledText(root, height=18, state="disabled", font=("Consolas", 9))
    txt.pack(fill="both", expand=True, padx=10, pady=8)

    def add_line(s):
        txt.configure(state="normal")
        txt.insert("end", s + "\n")
        txt.see("end")
        txt.configure(state="disabled")

    def poll():
        try:
            while True:
                add_line(q.get_nowait())
        except queue.Empty:
            pass
        th = worker["thread"]
        if th is not None and not th.is_alive():
            worker["thread"] = None
            set_running(False)
            if worker["stop"] is not None and not worker["stop"].is_set():
                add_line("%s  watching ended unexpectedly - restarting in 10 s (see rectifier.log)"
                         % datetime.now().strftime("%Y-%m-%d %H:%M:%S"))
                status_var.set("Restarting…")
                root.after(10000, lambda: (worker["thread"] is None and not worker.get("user_stopped")) and start())
        root.after(300, poll)

    def set_running(on):
        start_btn.configure(state="disabled" if on else "normal")
        stop_btn.configure(state="normal" if on else "disabled")
        status_var.set("Watching…" if on else "Stopped")

    def start():
        w, o, r = watch_var.get().strip(), out_var.get().strip(), ref_var.get().strip()
        w2, o2 = watch2_var.get().strip(), out2_var.get().strip()
        if not w or not os.path.isdir(w):
            messagebox.showerror(APP_NAME, "Choose an existing incoming folder 1.")
            return
        if not o:
            messagebox.showerror(APP_NAME, "Choose output folder 1.")
            return
        if bool(w2) != bool(o2):
            messagebox.showerror(APP_NAME, "For the second pair, fill in both incoming folder 2 and output folder 2 "
                                           "(or leave both empty).")
            return
        pairs = [(w, o)] + ([(w2, o2)] if w2 else [])
        problem = check_pairs(pairs)
        if problem:
            messagebox.showerror(APP_NAME, problem[0].upper() + problem[1:] + ".")
            return
        if r and not os.path.exists(r):
            messagebox.showerror(APP_NAME, "The extra references folder was not found:\n%s\n\n"
                                           "Clear the field to use the built-in references only." % r)
            return
        try:
            ref_path = reference_set(r or None)
            for rp in ref_path:
                load_reference(rp)
        except Exception as err:
            messagebox.showerror(APP_NAME, "Cannot use the reference waveforms:\n%s" % err)
            return
        try:
            for _, oo in pairs:
                os.makedirs(oo, exist_ok=True)
        except OSError as err:
            messagebox.showerror(APP_NAME, "Cannot create the output folder:\n%s" % err)
            return
        save_settings(dict(watch=w, out=o, watch2=w2, out2=o2, refs=r, figures=bool(fig_var.get()),
                           autostart=bool(auto_var.get())))
        h = QueueHandler()
        setup_logging([oo for _, oo in pairs], h)
        stop = threading.Event()
        th = threading.Thread(target=watch_loop, args=(pairs, ref_path, stop, bool(fig_var.get())),
                              daemon=True)
        worker.update(thread=th, stop=stop, user_stopped=False)
        th.start()
        set_running(True)

    def stop():
        worker["user_stopped"] = True
        if worker["stop"] is not None:
            worker["stop"].set()
            status_var.set("Stopping…")
            stop_btn.configure(state="disabled")

    def open_out(var=out_var):
        o = var.get().strip()
        if o and os.path.isdir(o):
            if sys.platform.startswith("win"):
                os.startfile(o)
            else:
                import subprocess
                subprocess.Popen(["open" if sys.platform == "darwin" else "xdg-open", o])

    def on_close():
        if worker["stop"] is not None:
            worker["stop"].set()
        save_settings(dict(watch=watch_var.get(), out=out_var.get(), watch2=watch2_var.get(), out2=out2_var.get(),
                           refs=ref_var.get(), figures=bool(fig_var.get()), autostart=bool(auto_var.get())))
        root.destroy()

    start_btn.configure(command=start)
    stop_btn.configure(command=stop)
    open_btn.configure(command=lambda: open_out(out_var))
    open2_btn.configure(command=lambda: open_out(out2_var))
    root.protocol("WM_DELETE_WINDOW", on_close)
    add_line("%s ready. Choose the folders and press Start watching." % APP_NAME)
    add_line("Detection only: the PD pulses are extracted with every phase exactly as recorded "
             "(no frequency, sync or phase correction).")
    add_line("Each file also gives <name>_PD_majority.pd2 (majority waveform polarity of each cluster) and, when "
             "found, <name>_PD_2ndSource.pd2 (opposite-polarity waveforms inside a cluster: another PD source).")
    add_line("Files from incoming folder 1 go to output folder 1, files from incoming folder 2 to output folder 2. "
             "Log lines are marked [1] or [2].")
    add_line("New .pd2 files are processed once they have finished copying. "
             "Each output folder gets its own rectifier_log.csv and rectifier.log.")
    root.after(300, poll)
    if auto_var.get() and not selftest and watch_var.get() and out_var.get():
        root.after(800, start)
    if selftest:
        root.after(1500, root.destroy)
    root.mainloop()
    return 0


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "--gui-selftest":
        sys.exit(gui(selftest=True))
    if len(sys.argv) > 1:
        sys.exit(main())
    sys.exit(gui())
