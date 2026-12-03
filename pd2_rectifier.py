#!/usr/bin/env python3
"""
pd2_rectifier.py - watch a folder for Techimp .pd2 files and rectify them.

For every new .pd2 file that lands in the watch folder, the programme:

  1. Finds the PD pulses: pulses whose FIRST SHARP SPIKE matches the spike of the
     general reference waveform (B1_083), upright or inverted, and which are
     followed by a SMALLER SPIKE that stands out from its surroundings, at any
     delay. Pulses that ring on after the main spike (apart from that second
     spike) are rejected as interference.
     File names and numbers play no part.
  2. Reconstructs the supply frequency from the times between those pulses (Ti).
     If Ti is too uncertain (fewer than 4 PD or bootstrap sd > 0.01 Hz) and the
     instrument locked to the sync, the locked-sync frequency is used.
  3. Finds where the sync was free-running, where it lost lock and where it
     relocked, from the instrument's own phase column.
  4. Recomputes every pulse phase as 360 * f * t + phi0, with phi0 taken from
     the file's own locked segment. If the file never locked, the drift of the
     free-running reference is removed and its mean position is kept
     (absolute phase is then unknown).
  5. Writes, into the output folder:
        <name>_PD_extracted.pd2     PD pulses only, corrected phase
        <name>_sync_corrected.pd2   every pulse, corrected phase
        <name>_analysis.png         diagnostic figure (if matplotlib is installed)
     and appends one line per file to rectifier_log.csv.

Waveforms and time stamps are copied unchanged. Only the phase column, the
pulse count, the data-block length and the sync-frequency field are rewritten.
Each file is processed using only its own data.

Usage
-----
    PD2Rectifier.exe                         opens the application window
    PD2Rectifier.exe --watch IN --out OUT    runs without a window (logs to OUT/rectifier.log)
    PD2Rectifier.exe ... --once              process what is there, then exit
    PD2Rectifier.exe ... --ref FILE          use another reference waveform (optional)

The reference waveform (gis_B1_waveform.txt, from B1_083) is built in. Only its
first spike is used. Another reference can be chosen in the window or with --ref
(two columns, time and amplitude, one header line, 500 samples at 10 ns).

From source: Python 3.8+, numpy, matplotlib (optional, figures), tkinter (window).
"""

import argparse
import csv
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
# PD recognition: first sharp spike + smaller isolated spike after it (any delay)
MAIN_PRE, MAIN_POST = 5, 16     # main-spike template: reference peak -50 ns .. +150 ns
CORE_PRE, CORE_POST = 3, 7      # spike-core template for the second spike: -30 .. +60 ns
TRIGGER_SAMPLE = 100            # instrument trigger position (1 us pre-trigger)
MAIN_SEARCH = 6                 # main peak searched within +/- 60 ns of the trigger
MAIN_NCC_MIN = 0.80             # main spike shape match (|correlation|)
MAIN_SNR_MIN = 8.0              # main spike above noise (high-passed, x noise rms)
SEC_MIN_DELAY = 30              # second spike at least 0.3 us after the main spike
SEC_NCC_MIN = 0.60              # second spike must be a sharp spike (either polarity)
SEC_SNR_MIN = 3.0               # second spike above noise
SEC_RATIO = (0.10, 1.00)        # second spike height relative to the main spike
SEC_STANDOUT = 1.2              # second spike >= 1.2 x anything between it and the main spike and
                                # anything in the 1 us after it (a distinct spike, not a ringing cycle)
SEC_BODY = (6, 8)               # samples before/after the second spike that belong to the spike itself
SEC_AFTER = 100                 # look 1 us past the second spike
MAIN_SETTLE = 15                # first 150 ns after the main peak belong to the main spike
RING_WINDOW = (15, 60)          # 0.15-0.6 us after the main spike ...
RING_MAX = 0.13                 # ... rms there (second spike excluded) <= 0.13 x main spike:
                                # PD settles between its spikes, interference rings on
HP_SAMPLES = 15                 # high-pass: remove a 150 ns moving average
NOISE_WINDOW = (5, 85)          # pre-trigger samples used for the noise level
MIN_PD_FOR_TI = 4               # minimum PD pulses to try Ti
METHOD_TAG = "|m3"              # stored with processed files; older results are redone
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


def detect_pd(w, ref, chunk=2000):
    """PD recognition on every pulse. Returns a dict of per-pulse arrays."""
    from numpy.lib.stride_tricks import sliding_window_view as swv
    pk = int(np.argmax(np.abs(ref)))
    main_t = _unit(ref[pk - MAIN_PRE:pk + MAIN_POST])
    core_t = _unit(ref[pk - CORE_PRE:pk + CORE_POST])
    n, L = w.shape
    out = dict(main_ncc=np.zeros(n), pos=np.zeros(n, int), main_snr=np.zeros(n), sec_snr=np.zeros(n),
               sec_ratio=np.zeros(n), sec_standout=np.zeros(n), sec_delay=np.full(n, np.nan), ring=np.zeros(n))
    idx = np.arange(L)
    b_pre, b_post = SEC_BODY
    for i0 in range(0, n, chunk):
        x = w[i0:i0 + chunk].astype(np.float64)
        m = len(x)
        r = np.arange(m)
        best = np.zeros(m)
        pos = np.full(m, TRIGGER_SAMPLE)
        for p in range(TRIGGER_SAMPLE - MAIN_SEARCH, TRIGGER_SAMPLE + MAIN_SEARCH + 1):
            seg = x[:, p - MAIN_PRE:p + MAIN_POST]
            seg = seg - seg.mean(1, keepdims=True)
            c = (seg @ main_t) / (np.linalg.norm(seg, axis=1) + 1e-12)
            u = np.abs(c) > np.abs(best)
            best[u] = c[u]
            pos[u] = p
        h = _highpass(x)
        a = np.abs(h)
        noise = h[:, NOISE_WINDOW[0]:NOISE_WINDOW[1]].std(1) + 1e-12
        main_amp = a[r, pos] + 1e-12
        # sharp-spike shape at every position (either polarity)
        nlen = CORE_PRE + CORE_POST
        v = swv(h, nlen, axis=1)
        vm = v - v.mean(2, keepdims=True)
        nc = np.zeros((m, L))
        nc[:, CORE_PRE:CORE_PRE + v.shape[1]] = (vm @ core_t) / (np.linalg.norm(vm, axis=2) + 1e-12)
        # largest excursion between the settled main spike and each position (before its body) ...
        masked = np.where(idx[None, :] >= pos[:, None] + MAIN_SETTLE, a, 0.0)
        pref = np.maximum.accumulate(masked, axis=1)
        before = np.zeros((m, L))
        before[:, b_pre:] = pref[:, :L - b_pre]
        # ... and in the 1 us after it (after its body)
        ap = np.pad(a, ((0, 0), (0, SEC_AFTER + 1)))
        after = swv(ap, SEC_AFTER - b_post + 1, axis=1).max(2)[:, b_post:b_post + L]
        standout = a / np.maximum(np.maximum(before, after), 3.0 * noise[:, None])
        local = a >= np.maximum(np.roll(a, 1, 1), np.roll(a, -1, 1))
        ok = ((idx[None, :] >= pos[:, None] + SEC_MIN_DELAY) & (idx[None, :] < L - b_post)
              & local & (np.abs(nc) >= SEC_NCC_MIN))
        score = np.where(ok, standout, 0.0)
        j = np.argmax(score, 1)
        sec = np.where(score[r, j] > 0, a[r, j], 0.0)
        # ringing after the main spike, the second spike's own body left out
        ri = np.clip(pos[:, None] + np.arange(*RING_WINDOW)[None, :], 0, L - 1)
        keep = ~((ri >= j[:, None] - 8) & (ri <= j[:, None] + 10))
        hv = h[r[:, None], ri]
        ring = np.sqrt((hv ** 2 * keep).sum(1) / np.maximum(keep.sum(1), 1)) / main_amp
        sl = slice(i0, i0 + m)
        out["main_ncc"][sl] = best
        out["pos"][sl] = pos
        out["main_snr"][sl] = main_amp / noise
        out["sec_snr"][sl] = sec / noise
        out["sec_ratio"][sl] = sec / main_amp
        out["sec_standout"][sl] = score[r, j]
        out["sec_delay"][sl] = np.where(sec > 0, (j - pos) * 0.01, np.nan)
        out["ring"][sl] = ring
    out["is_pd"] = ((np.abs(out["main_ncc"]) >= MAIN_NCC_MIN) & (out["main_snr"] >= MAIN_SNR_MIN)
                    & (out["sec_snr"] >= SEC_SNR_MIN) & (out["sec_ratio"] >= SEC_RATIO[0])
                    & (out["sec_ratio"] <= SEC_RATIO[1]) & (out["sec_standout"] >= SEC_STANDOUT)
                    & (out["ring"] <= RING_MAX))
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
    ph, t, w = d["ph"], d["t"], d["w"]
    n = d["n"]
    res = dict(n=n, notes=[])
    if n == 0:
        res["notes"].append("no pulses in file")
        return res
    det = detect_pd(w, ref)
    c = det["main_ncc"]
    sel = np.where(det["is_pd"])[0]
    flip = (c[sel] < 0).astype(float)        # inverted main spike = opposite polarity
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

    # free-running period at the start
    pre = segs[0] if segs else None
    f_free = f + pre["slope"] / 360.0 if pre is not None and "slope" in pre else None
    losses = [(float(t[a - 1]), float(t[min(b, n - 1)])) for a, b in events]

    pos_idx = sel[peak[sel] > 0]
    neg_idx = sel[peak[sel] < 0]
    res.update(f=f, f_src=f_src, f_ti=f_ti, sd_ti=sd_ti, coh_ti=coh_ti, f_lock=f_lock, f_instr=f_instr,
               f_free=f_free, phi0=phi0, phase=phase, mode=mode, losses=losses, lock=lock,
               resid=r, lock_dev=dev, n_pos=len(pos_idx), n_neg=len(neg_idx),
               cl_pos=circ_mean(phase[pos_idx]) if len(pos_idx) else None,
               cl_neg=circ_mean(phase[neg_idx]) if len(neg_idx) else None,
               sec_delay_us=float(np.nanmedian(det["sec_delay"][sel])) if len(sel) else None)
    return res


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
    fig, ax = plt.subplots(1, 3, figsize=(18, 4.2))
    a = ax[0]
    a.plot(t[::max(1, len(t) // 4000)], res["resid"][::max(1, len(t) // 4000)], ".", ms=2, color="#555")
    if res["lock"] is not None:
        a.axvspan(t[0], res["lock"]["t0"], color="#ff7f0e", alpha=.1, label="before lock")
        for lo, hi in res["losses"]:
            a.axvspan(lo, hi, color="#d62728", alpha=.25, label="sync lost %.3f-%.3f s" % (lo, hi))
    else:
        a.axvspan(t[0], t[-1], color="#ff7f0e", alpha=.1, label="never locked")
    a.set_ylim(0, 360)
    a.set_xlabel("time [s]")
    a.set_ylabel("instrument phase - %.3f Hz model [deg]" % res["f"])
    a.set_title("%s sync reference (f from %s)" % (name, res["f_src"]), fontsize=9)
    a.legend(fontsize=7)
    a = ax[1]
    if len(t) > 200:
        a.hist2d(phase, peak, bins=[180, 120], cmap="Greys", norm=LogNorm())
    p = sel[peak[sel] > 0]
    q = sel[peak[sel] < 0]
    a.scatter(phase[p], peak[p], s=14, color="#d62728", label="+ve pulses (%d)" % len(p))
    a.scatter(phase[q], peak[q], s=14, color="#1f77b4", label="-ve pulses (%d)" % len(q))
    a.set_xlim(0, 360)
    a.set_xticks(range(0, 361, 45))
    a.set_xlabel("corrected phase [deg]")
    a.set_ylabel("peak [mV]")
    a.set_title("%s corrected PRPD (%s)" % (name, res["mode"]), fontsize=9)
    if a.get_legend_handles_labels()[1]:
        a.legend(fontsize=7)
    a = ax[2]
    x = np.arange(SAMPLES) * 0.01
    for i in p:
        a.plot(x, w[i] * 1e3, color="#d62728", lw=.4, alpha=.4)
    for i in q:
        a.plot(x, w[i] * 1e3, color="#1f77b4", lw=.4, alpha=.4)
    if ref is not None:
        a.plot(x, ref * 1e3, "k", lw=1.1, label="reference")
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
DEFAULT_REFERENCE = "gis_B1_waveform.txt"   # general reference (B1_083); only its first spike is used


LOG_FIELDS = ["processed_at", "file", "reference", "pulses", "status", "frequency_hz", "frequency_source",
              "ti_frequency_hz", "ti_sd_hz", "locked_sync_hz", "sync_lost_windows_s", "phase_mode",
              "phi0_deg", "max_dev_from_lock_deg", "extracted", "extracted_pos", "extracted_neg",
              "pos_cluster_deg", "neg_cluster_deg", "second_spike_delay_us", "original_sync_field", "notes"]


def fmt(v, nd=4):
    if v is None:
        return ""
    if isinstance(v, float):
        return ("%." + str(nd) + "f") % v
    return str(v)


def process_file(src, out_dir, ref_path, make_fig=True):
    base = os.path.basename(src)
    name = os.path.splitext(base)[0]
    row = dict(processed_at=datetime.now().isoformat(timespec="seconds"), file=base)
    ref = load_reference(ref_path)
    d = read_pd2(src)
    res = analyse(d, ref)
    row.update(reference=os.path.basename(ref_path), pulses=d["n"], original_sync_field=fmt(float(d["sync_f"]), 6))
    row["_state"] = METHOD_TAG
    if d["n"] == 0 or res.get("f") is None:
        row.update(status="skipped", notes="; ".join(res["notes"]))
        row["_state"] = METHOD_TAG + "|skipped"
        return row
    written = []
    if len(res["sel"]):
        p = os.path.join(out_dir, name + "_PD_extracted.pd2")
        write_pd2(p, d, res["sel"], res["phase"], res["f"])
        written.append(p)
    else:
        res["notes"].append("no PD pulses found - no extracted file")
    p = os.path.join(out_dir, name + "_sync_corrected.pd2")
    write_pd2(p, d, np.arange(d["n"]), res["phase"], res["f"])
    written.append(p)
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
    row.update(status="ok", frequency_hz=fmt(res["f"]), frequency_source=res["f_src"],
               ti_frequency_hz=fmt(res["f_ti"]), ti_sd_hz=fmt(res["sd_ti"]), locked_sync_hz=fmt(res["f_lock"]),
               sync_lost_windows_s=" ".join("%.3f-%.3f" % w for w in res["losses"]),
               phase_mode=res["mode"], phi0_deg=fmt(res["phi0"], 1), max_dev_from_lock_deg=fmt(res["lock_dev"], 1),
               extracted=len(res["sel"]), extracted_pos=res["n_pos"], extracted_neg=res["n_neg"],
               pos_cluster_deg=fmt(res["cl_pos"], 0), neg_cluster_deg=fmt(res["cl_neg"], 0),
               second_spike_delay_us=fmt(res["sec_delay_us"], 2), notes="; ".join(res["notes"]))
    return row


def append_log(out_dir, row):
    path = os.path.join(out_dir, "rectifier_log.csv")
    new = not os.path.exists(path)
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
    json.dump(state, open(tmp, "w"), indent=1)
    os.replace(tmp, p)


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
        if already_done(e, sig, state, out_dir) or FAILED.get(e) == sig:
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
                log.info("  %s: %s pulses, PD found %s (+%s / -%s), f=%s Hz (%s), %s", e, row.get("pulses"),
                         row.get("extracted", 0), row.get("extracted_pos", 0), row.get("extracted_neg", 0),
                         row.get("frequency_hz", "-"), row.get("frequency_source", "-"), row.get("phase_mode", ""))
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
        append_log(out_dir, row)
        pending.pop(e, None)
        if row.get("status") == "error":
            FAILED[e] = sig          # not remembered: retried after a restart
            continue
        FAILED.pop(e, None)
        state[e] = sig + row.get("_state", "")
        save_state(out_dir, state)


# ----------------------------------------------------------------------------
# Application: folders, settings, watcher thread
# ----------------------------------------------------------------------------
APP_NAME = "PD2 Rectifier"
FROZEN = getattr(sys, "frozen", False)


def app_dir():
    """Folder of the .exe (frozen) or of this script."""
    return os.path.dirname(sys.executable if FROZEN else os.path.abspath(__file__))


def reference_file(user_ref=None):
    """The reference waveform to use: the user's file if given and present, else the built-in one."""
    if user_ref and os.path.isfile(user_ref):
        return user_ref
    if user_ref:
        log.warning("reference %s not found - using the built-in reference", user_ref)
    for d in (os.path.join(getattr(sys, "_MEIPASS", app_dir()), "references"), os.path.join(app_dir(), "references")):
        p = os.path.join(d, DEFAULT_REFERENCE)
        if os.path.isfile(p):
            return p
    raise PD2Error("built-in reference %s is missing" % DEFAULT_REFERENCE)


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


def setup_logging(out_dir, extra_handler=None):
    for h in list(log.handlers):
        log.removeHandler(h)
        h.close()
    log.setLevel(logging.INFO)
    log.propagate = False
    fmt_ = logging.Formatter("%(asctime)s %(message)s", "%Y-%m-%d %H:%M:%S")
    hs = [logging.FileHandler(os.path.join(out_dir, "rectifier.log"))]
    if sys.stdout is not None:
        hs.append(logging.StreamHandler(sys.stdout))
    if extra_handler is not None:
        hs.append(extra_handler)
    for h in hs:
        h.setFormatter(fmt_)
        log.addHandler(h)


def watch_loop(watch, out_dir, ref_path, stop_event, make_fig=True, interval=5.0, settle=3.0,
               reprocess=False, once=False):
    """Run until stop_event is set (or one pass if once=True)."""
    import threading  # noqa: F401  (stop_event is a threading.Event)
    os.makedirs(out_dir, exist_ok=True)
    if os.path.abspath(watch) == os.path.abspath(out_dir):
        log.error("the incoming and output folders must be different")
        return 2
    state = {} if reprocess else load_state(out_dir)
    pending = {}
    try:
        load_reference(ref_path)
    except Exception as err:
        log.error("cannot use reference %s: %s", ref_path, err)
        return 2
    log.info("watching %s -> %s (reference: %s)", watch, out_dir, os.path.basename(ref_path))
    if once:
        scan(watch, out_dir, ref_path, state, pending, make_fig, 0)
        return 0
    while not stop_event.is_set():
        scan(watch, out_dir, ref_path, state, pending, make_fig, settle)
        stop_event.wait(interval)
    log.info("stopped")
    return 0


def main(argv=None):
    import threading
    ap = argparse.ArgumentParser(description="Watch a folder and rectify Techimp .pd2 files. "
                                             "Run without arguments to open the application window.")
    ap.add_argument("--watch", required=True, help="folder where new .pd2 files arrive")
    ap.add_argument("--out", required=True, help="folder for rectified files (created if missing)")
    ap.add_argument("--ref", default=None, help="reference waveform file (default: built-in B1_083 reference)")
    ap.add_argument("--once", action="store_true", help="process the files present now, then exit")
    ap.add_argument("--interval", type=float, default=5.0, help="seconds between folder scans (default 5)")
    ap.add_argument("--settle", type=float, default=3.0,
                    help="seconds a file must stay unchanged before it is processed (default 3)")
    ap.add_argument("--no-figures", action="store_true", help="do not write _analysis.png figures")
    ap.add_argument("--reprocess", action="store_true", help="forget earlier runs and process every file again")
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    setup_logging(a.out)
    stop = threading.Event()
    try:
        return watch_loop(a.watch, a.out, reference_file(a.ref), stop, not a.no_figures, a.interval,
                          a.settle, a.reprocess, a.once)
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
    root.geometry("860x520")
    root.minsize(640, 380)

    watch_var = tk.StringVar(value=settings.get("watch", ""))
    out_var = tk.StringVar(value=settings.get("out", ""))
    ref_var = tk.StringVar(value=settings.get("ref", ""))
    fig_var = tk.BooleanVar(value=settings.get("figures", True))
    auto_var = tk.BooleanVar(value=settings.get("autostart", False))
    status_var = tk.StringVar(value="Stopped")
    worker = {"thread": None, "stop": None}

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

    folder_row(0, "Incoming folder", watch_var, "Folder where new .pd2 files arrive")
    folder_row(1, "Output folder", out_var, "Folder for rectified files")
    folder_row(2, "Reference waveform", ref_var, "Optional reference waveform (.txt)", pick_file=True)
    frm.columnconfigure(1, weight=1)
    tk.Label(frm, text="(optional – leave empty to use the built-in B1_083 reference; file names do not matter)",
             fg="#666", anchor="w").grid(row=3, column=1, sticky="w", padx=4)

    bar = tk.Frame(root, padx=10)
    bar.pack(fill="x")
    start_btn = tk.Button(bar, text="Start watching", width=16)
    stop_btn = tk.Button(bar, text="Stop", width=10, state="disabled")
    open_btn = tk.Button(bar, text="Open output folder", width=18)
    start_btn.pack(side="left")
    stop_btn.pack(side="left", padx=6)
    open_btn.pack(side="left")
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
        root.after(300, poll)

    def set_running(on):
        start_btn.configure(state="disabled" if on else "normal")
        stop_btn.configure(state="normal" if on else "disabled")
        status_var.set("Watching…" if on else "Stopped")

    def start():
        w, o, r = watch_var.get().strip(), out_var.get().strip(), ref_var.get().strip()
        if not w or not os.path.isdir(w):
            messagebox.showerror(APP_NAME, "Choose an existing incoming folder.")
            return
        if not o:
            messagebox.showerror(APP_NAME, "Choose an output folder.")
            return
        if os.path.abspath(w) == os.path.abspath(o):
            messagebox.showerror(APP_NAME, "The incoming and output folders must be different.")
            return
        if r and not os.path.isfile(r):
            messagebox.showerror(APP_NAME, "The reference waveform file was not found:\n%s\n\n"
                                           "Clear the field to use the built-in reference." % r)
            return
        try:
            ref_path = reference_file(r or None)
            load_reference(ref_path)
        except Exception as err:
            messagebox.showerror(APP_NAME, "Cannot use the reference waveform:\n%s" % err)
            return
        try:
            os.makedirs(o, exist_ok=True)
        except OSError as err:
            messagebox.showerror(APP_NAME, "Cannot create the output folder:\n%s" % err)
            return
        save_settings(dict(watch=w, out=o, ref=r, figures=bool(fig_var.get()), autostart=bool(auto_var.get())))
        h = QueueHandler()
        setup_logging(o, h)
        stop = threading.Event()
        th = threading.Thread(target=watch_loop, args=(w, o, ref_path, stop, bool(fig_var.get())),
                              daemon=True)
        worker.update(thread=th, stop=stop)
        th.start()
        set_running(True)

    def stop():
        if worker["stop"] is not None:
            worker["stop"].set()
            status_var.set("Stopping…")
            stop_btn.configure(state="disabled")

    def open_out():
        o = out_var.get().strip()
        if o and os.path.isdir(o):
            if sys.platform.startswith("win"):
                os.startfile(o)
            else:
                import subprocess
                subprocess.Popen(["open" if sys.platform == "darwin" else "xdg-open", o])

    def on_close():
        if worker["stop"] is not None:
            worker["stop"].set()
        save_settings(dict(watch=watch_var.get(), out=out_var.get(), ref=ref_var.get(),
                           figures=bool(fig_var.get()), autostart=bool(auto_var.get())))
        root.destroy()

    start_btn.configure(command=start)
    stop_btn.configure(command=stop)
    open_btn.configure(command=open_out)
    root.protocol("WM_DELETE_WINDOW", on_close)
    add_line("%s ready. Choose the folders and press Start watching." % APP_NAME)
    add_line("New .pd2 files are processed once they have finished copying. "
             "Results and rectifier_log.csv go to the output folder.")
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
