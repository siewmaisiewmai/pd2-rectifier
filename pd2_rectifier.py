#!/usr/bin/env python3
"""
pd2_rectifier.py - watch a folder for Techimp .pd2 files and rectify them.

For every new .pd2 file that lands in the watch folder, the programme:

  1. Picks the reference waveform for the file's bay from its name
     (B1_083.pd2 -> gis_B1_waveform.txt, B2.069.pd2 -> gis_B2_waveform.txt ...).
  2. Finds the pulses whose shape matches the reference, upright or inverted
     (normalised cross-correlation >= 0.70 over 0.8-3.2 us, +/-60 ns shift).
  3. Reconstructs the supply frequency from the times between those pulses (Ti).
     If Ti is too uncertain (fewer than 4 matches or bootstrap sd > 0.01 Hz)
     and the instrument locked to the sync, the locked-sync frequency is used.
  4. Finds where the sync was free-running, where it lost lock and where it
     relocked, from the instrument's own phase column.
  5. Recomputes every pulse phase as 360 * f * t + phi0, with phi0 taken from
     the file's own locked segment. If the file never locked, the drift of the
     free-running reference is removed and its mean position is kept
     (absolute phase is then unknown).
  6. Writes, into the output folder:
        <name>_PD_extracted.pd2     matching pulses only, corrected phase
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

The sensor name is the letters+digits at the start of the file name (B1_083 -> B1,
Y2.062 -> Y2). Files with no reference for their sensor are still sync-corrected;
PD extraction needs a reference, and they are redone automatically once one is added.

References: B1, B2 and B3 are built in. For another sensor put gis_<NAME>_waveform.txt
(two tab-separated columns, time and amplitude, one header line, 500 samples at
10 ns) in a "references" folder next to the .exe, or choose an extra references
folder in the window (--refs on the command line). A file there overrides the
built-in one of the same name.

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
NCC_THRESHOLD = 0.70        # shape-match threshold (absolute correlation)
NCC_WINDOW = (80, 320)      # samples compared (0.8-3.2 us)
NCC_MAX_SHIFT = 6           # +/- samples (60 ns)
MIN_PD_FOR_TI = 4           # minimum matched pulses to try Ti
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
    if len(ref) < NCC_WINDOW[1] + NCC_MAX_SHIFT:
        raise PD2Error("reference %s has only %d samples" % (path, len(ref)))
    return ref


def shape_match(w, ref):
    a, b = NCC_WINDOW
    r = ref[a:b] - ref[a:b].mean()
    r = r / np.linalg.norm(r)
    best = np.zeros(len(w))
    for s in range(-NCC_MAX_SHIFT, NCC_MAX_SHIFT + 1):
        x = w[:, a + s:b + s].astype(np.float64)
        x = x - x.mean(1, keepdims=True)
        x /= np.linalg.norm(x, axis=1, keepdims=True) + 1e-12
        c = x @ r
        upd = np.abs(c) > np.abs(best)
        best[upd] = c[upd]
    return best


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
    if ref is None:          # no reference for this sensor: sync rectification only
        c = np.zeros(n)
        res["notes"].append("no reference waveform - sync corrected only, no PD extraction")
    else:
        c = shape_match(w, ref)
    sel = np.where(np.abs(c) >= NCC_THRESHOLD)[0]
    flip = (c[sel] < 0).astype(float)
    peak = np.where(w.max(1) > -w.min(1), w.max(1), w.min(1))
    res.update(ncc=c, sel=sel, peak=peak)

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
               n_borderline=int(((np.abs(c) >= 0.6) & (np.abs(c) < NCC_THRESHOLD)).sum()))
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
# Sensor / bay key = the letters+digits at the start of the name: B1_083 -> B1, Y2.062 -> Y2, R3-101 -> R3
BAY_RE = re.compile(r"^([A-Za-z]+\d+)")
BAY_RE_ANY = re.compile(r"([A-Za-z]+\d+)")


def bay_of(name):
    m = BAY_RE.match(name) or BAY_RE_ANY.search(name)
    return m.group(1).upper() if m else None


def find_reference(bay, ref_dirs):
    fname = "gis_%s_waveform.txt" % bay
    for r in ref_dirs:
        if r and os.path.exists(os.path.join(r, fname)):
            return os.path.join(r, fname)
    return None
LOG_FIELDS = ["processed_at", "file", "bay", "reference", "pulses", "status", "frequency_hz", "frequency_source",
              "ti_frequency_hz", "ti_sd_hz", "locked_sync_hz", "sync_lost_windows_s", "phase_mode",
              "phi0_deg", "max_dev_from_lock_deg", "extracted", "extracted_pos", "extracted_neg",
              "pos_cluster_deg", "neg_cluster_deg", "borderline_0.60_0.70", "original_sync_field", "notes"]


def fmt(v, nd=4):
    if v is None:
        return ""
    if isinstance(v, float):
        return ("%." + str(nd) + "f") % v
    return str(v)


def process_file(src, out_dir, ref_dir, make_fig=True):
    base = os.path.basename(src)
    name = os.path.splitext(base)[0]
    row = dict(processed_at=datetime.now().isoformat(timespec="seconds"), file=base)
    bay = bay_of(name)
    ref_dirs = [ref_dir] if isinstance(ref_dir, str) else list(ref_dir)
    ref_path = find_reference(bay, ref_dirs) if bay else None
    ref = load_reference(ref_path) if ref_path else None
    d = read_pd2(src)
    res = analyse(d, ref)
    if ref is None:
        res["notes"].insert(0, "add gis_%s_waveform.txt to the references folder to extract PD; the file is then "
                               "processed again automatically" % bay if bay else
                               "no sensor name (e.g. Y1, B2) at the start of the file name")
    row.update(bay=bay or "", reference=os.path.basename(ref_path) if ref_path else "none", pulses=d["n"],
               original_sync_field=fmt(float(d["sync_f"]), 6))
    row["_state"] = "" if ref is not None else "|noref:%s" % (bay or "")
    if d["n"] == 0 or res.get("f") is None:
        row.update(status="skipped", notes="; ".join(res["notes"]))
        row["_state"] = "|skipped"
        return row
    written = []
    if len(res["sel"]):
        p = os.path.join(out_dir, name + "_PD_extracted.pd2")
        write_pd2(p, d, res["sel"], res["phase"], res["f"])
        written.append(p)
    else:
        res["notes"].append("no pulses match the reference - no extracted file")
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
    row.update(status="ok" if ref is not None else "sync corrected only", frequency_hz=fmt(res["f"]), frequency_source=res["f_src"],
               ti_frequency_hz=fmt(res["f_ti"]), ti_sd_hz=fmt(res["sd_ti"]), locked_sync_hz=fmt(res["f_lock"]),
               sync_lost_windows_s=" ".join("%.3f-%.3f" % w for w in res["losses"]),
               phase_mode=res["mode"], phi0_deg=fmt(res["phi0"], 1), max_dev_from_lock_deg=fmt(res["lock_dev"], 1),
               extracted=len(res["sel"]), extracted_pos=res["n_pos"], extracted_neg=res["n_neg"],
               pos_cluster_deg=fmt(res["cl_pos"], 0), neg_cluster_deg=fmt(res["cl_neg"], 0),
               **{"borderline_0.60_0.70": res["n_borderline"]}, notes="; ".join(res["notes"]))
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


def already_done(e, sig, state, out_dir, ref_dirs):
    v = state.get(e)
    if not v or not v.startswith(sig):
        return False
    tag = v[len(sig):]
    if tag == "|skipped":
        return True
    if tag.startswith("|noref:"):
        bay = tag[len("|noref:"):]
        return not (bay and find_reference(bay, ref_dirs))   # redo once a reference appears
    name = os.path.splitext(e)[0]
    return os.path.exists(os.path.join(out_dir, name + "_sync_corrected.pd2"))


def scan(watch, out_dir, ref_dir, state, pending, make_fig, settle_s):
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
        ref_dirs = [ref_dir] if isinstance(ref_dir, str) else list(ref_dir)
        if already_done(e, sig, state, out_dir, ref_dirs) or FAILED.get(e) == sig:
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
            row = process_file(src, out_dir, ref_dir, make_fig)
            log.info("  %s: %s pulses, f=%s Hz (%s), extracted %s, %s", e, row.get("pulses"),
                     row.get("frequency_hz", "-"), row.get("frequency_source", "-"), row.get("extracted", 0),
                     row.get("phase_mode", row.get("notes", "")))
            if row.get("reference") == "none":
                log.info("  %s: no reference for sensor %s - sync corrected only. Add gis_%s_waveform.txt to "
                         "the references folder to extract PD.", e, row.get("bay") or "?", row.get("bay") or "<name>")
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


def reference_dirs(extra=None):
    """User references (next to the app, or given) first, then the built-in ones."""
    dirs = []
    if extra:
        dirs.append(extra)
    dirs.append(os.path.join(app_dir(), "references"))
    dirs.append(os.path.join(getattr(sys, "_MEIPASS", app_dir()), "references"))
    return dirs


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


def watch_loop(watch, out_dir, ref_dirs, stop_event, make_fig=True, interval=5.0, settle=3.0,
               reprocess=False, once=False):
    """Run until stop_event is set (or one pass if once=True)."""
    import threading  # noqa: F401  (stop_event is a threading.Event)
    os.makedirs(out_dir, exist_ok=True)
    if os.path.abspath(watch) == os.path.abspath(out_dir):
        log.error("the incoming and output folders must be different")
        return 2
    state = {} if reprocess else load_state(out_dir)
    pending = {}
    log.info("watching %s -> %s", watch, out_dir)
    if once:
        scan(watch, out_dir, ref_dirs, state, pending, make_fig, 0)
        return 0
    while not stop_event.is_set():
        scan(watch, out_dir, ref_dirs, state, pending, make_fig, settle)
        stop_event.wait(interval)
    log.info("stopped")
    return 0


def main(argv=None):
    import threading
    ap = argparse.ArgumentParser(description="Watch a folder and rectify Techimp .pd2 files. "
                                             "Run without arguments to open the application window.")
    ap.add_argument("--watch", required=True, help="folder where new .pd2 files arrive")
    ap.add_argument("--out", required=True, help="folder for rectified files (created if missing)")
    ap.add_argument("--refs", default=None, help="extra folder with gis_<BAY>_waveform.txt references "
                                                 "(built-in B1/B2/B3 are always available)")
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
        return watch_loop(a.watch, a.out, reference_dirs(a.refs), stop, not a.no_figures, a.interval,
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
    refs_var = tk.StringVar(value=settings.get("refs", ""))
    fig_var = tk.BooleanVar(value=settings.get("figures", True))
    auto_var = tk.BooleanVar(value=settings.get("autostart", False))
    status_var = tk.StringVar(value="Stopped")
    worker = {"thread": None, "stop": None}

    frm = tk.Frame(root, padx=10, pady=8)
    frm.pack(fill="x")

    def folder_row(r, label, var, hint):
        tk.Label(frm, text=label, anchor="w", width=18).grid(row=r, column=0, sticky="w", pady=3)
        e = tk.Entry(frm, textvariable=var)
        e.grid(row=r, column=1, sticky="ew", padx=4)

        def browse():
            d = filedialog.askdirectory(title=hint, initialdir=var.get() or os.path.expanduser("~"))
            if d:
                var.set(os.path.normpath(d))
        tk.Button(frm, text="Browse…", command=browse, width=10).grid(row=r, column=2)
        return e

    folder_row(0, "Incoming folder", watch_var, "Folder where new .pd2 files arrive")
    folder_row(1, "Output folder", out_var, "Folder for rectified files")
    folder_row(2, "Extra references", refs_var, "Optional folder with gis_<BAY>_waveform.txt files")
    frm.columnconfigure(1, weight=1)
    tk.Label(frm, text="(optional – B1, B2 and B3 references are built in)", fg="#666", anchor="w").grid(
        row=3, column=1, sticky="w", padx=4)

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
        w, o, r = watch_var.get().strip(), out_var.get().strip(), refs_var.get().strip()
        if not w or not os.path.isdir(w):
            messagebox.showerror(APP_NAME, "Choose an existing incoming folder.")
            return
        if not o:
            messagebox.showerror(APP_NAME, "Choose an output folder.")
            return
        if os.path.abspath(w) == os.path.abspath(o):
            messagebox.showerror(APP_NAME, "The incoming and output folders must be different.")
            return
        try:
            os.makedirs(o, exist_ok=True)
        except OSError as err:
            messagebox.showerror(APP_NAME, "Cannot create the output folder:\n%s" % err)
            return
        save_settings(dict(watch=w, out=o, refs=r, figures=bool(fig_var.get()), autostart=bool(auto_var.get())))
        h = QueueHandler()
        setup_logging(o, h)
        stop = threading.Event()
        th = threading.Thread(target=watch_loop, args=(w, o, reference_dirs(r or None), stop, bool(fig_var.get())),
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
        save_settings(dict(watch=watch_var.get(), out=out_var.get(), refs=refs_var.get(),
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
