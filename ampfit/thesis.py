"""Temperature and gain-drift correction as in K. von Schoeler's PhD thesis (ch. 3.4, 3.5, appendix A.6).

What our data allows (one pixel, events around the 122 keV line, one temperature reading T4 per event):
- "Temperature information" = T4 of events whose reading was co-triggered with the event (T4dt < 1 ms). Those exist
  only for t < ~2816 s; later events carry a placeholder (44) or a reused stale value and get no correction.
- Readings far from the median (>25%) are dropped as non-physical (stand-in for the thesis' visual inspection).
- Hold-off: a reading is dropped if this pixel had another event less than hold_off seconds before it (the thesis
  holds off against pulses in the temperature channel, which we cannot see). Scanned like in the thesis.
- Natural cubic spline through the remaining readings vs time, evaluated at every event inside their time span.
- Plain linear fit A = c0 + c1 T on the calibration-line events, A_corr = A / (c0 + c1 T) (eq. 3.8), scaled back to
  ADC by the median line amplitude.
- Gain drift (after the temperature correction): time intervals of length dt, A~ = A_corr <A>_all / <A>_interval,
  means over calibration-line events (eq. 3.9). dt from a scan fitted with R = a2/dt + a1 dt + a0 (eq. A.1).
Calibration line = the 122 keV line itself (the only one here; the thesis corrects on one line and measures on another).
"""
import numpy as np
from scipy.interpolate import CubicSpline

from .common import fwhm_of, robust_sigma
from .figures import figure, line, points

HOLD_OFF_GRID = [0.0, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 1.0]
DRIFT_DT_GRID = [30.0, 45.0, 60.0, 90.0, 120.0, 180.0, 300.0, 450.0, 600.0, 900.0, 1200.0, 1800.0, 3000.0]


def _fwhm_ev(a):
    r = fwhm_of(np.asarray(a, float))
    return r.get("fwhm_eV"), r.get("fwhm_eV_err")


def readings(meta):
    """Event times (s) and the co-triggered, physical T4 readings."""
    ts = meta["Timestamp"].astype(float) * 1e-9
    T = meta["T4"].astype(float)
    unc = meta["T4_uncertainty"].astype(float)
    age = meta["T4dt"].astype(float) * 1e-9
    cotrig = (age < 1e-3) & np.isfinite(unc) & (T != 44)
    med = np.median(T[cotrig])
    physical = np.abs(T / med - 1) < 0.25
    return ts, T, cotrig, cotrig & physical


def temperature_correct(meta, A, line, hold_off):
    ts, T, cotrig, node0 = readings(meta)
    order = np.argsort(ts)
    prev_gap = np.full(len(ts), np.inf)
    prev_gap[order[1:]] = np.diff(ts[order])
    node = node0 & (prev_gap > hold_off)
    sp = CubicSpline(ts[node], T[node], bc_type="natural")
    inside = (ts >= ts[node].min()) & (ts <= ts[node].max())
    Te = np.where(inside, sp(ts), np.nan)
    fit = line & inside
    c1, c0 = np.polyfit(Te[fit], A[fit], 1)
    scale = float(np.median(A[fit]))
    Ac = A / (c0 + c1 * Te) * scale
    stats = dict(n_T_readings_cotriggered=int(cotrig.sum()), n_T_readings_nonphysical=int((cotrig & ~node0).sum()),
                 n_T_nodes=int(node.sum()), T_span_s=[float(ts[node].min()), float(ts[node].max())],
                 n_T_fit=int(fit.sum()), n_T_corrected=int(np.isfinite(Ac).sum()), T_c0=float(c0), T_c1=float(c1),
                 T_corr=float(np.corrcoef(Te[fit], A[fit])[0, 1]), T_hold_off_s=float(hold_off))
    return Ac, Te, fit, stats


def calibration_events(Ac, sel):
    """Events of the calibration line: selected (G <= 2 / clean), corrected, within 4 robust sigma of the line."""
    ok = np.isfinite(Ac) & sel
    m, s = np.median(Ac[ok]), robust_sigma(Ac[ok])
    return ok & (np.abs(Ac - m) <= 4 * s)


def gain_drift_correct(ts, Ac, cal, dt):
    ok = np.isfinite(Ac)
    t0, t1 = ts[ok].min(), ts[ok].max()
    edges = np.arange(t0, t1 + dt, dt)
    k = np.clip(np.digitize(ts, edges) - 1, 0, len(edges) - 2)
    means = np.array([Ac[cal & (k == j)].mean() if np.any(cal & (k == j)) else np.nan for j in range(len(edges) - 1)])
    fac = Ac[cal].mean() / means[k]
    fac[~np.isfinite(fac)] = 1.0
    return Ac * fac, len(edges) - 1


def corrections(meta, A, G, line_window, hold_off, drift_dt, log=print):
    """Returns (amplitude_temp, amplitude_final, columns, stats, scans)."""
    line = (G <= 2) & (np.abs(A - np.median(A)) <= line_window)
    scans = {}
    if hold_off < 0:  # thesis: hold-off chosen by the best resolution
        rows = []
        for h in HOLD_OFF_GRID:
            Ac, _, _, st = temperature_correct(meta, A, line, h)
            f, e = _fwhm_ev(Ac)
            rows.append((h, f, e, st["n_T_nodes"]))
            log(f"  hold-off {h:5.2f} s: {st['n_T_nodes']} readings kept, T-corrected FWHM {f:.1f} ± {e:.1f} eV")
        scans["hold_off"] = rows
        hold_off = min(rows, key=lambda r: r[1])[0]
        log(f"hold-off chosen: {hold_off} s")
    Ac, Te, fit, st = temperature_correct(meta, A, line, hold_off)
    ts = meta["Timestamp"].astype(float) * 1e-9
    cal = calibration_events(Ac, G <= 2)
    Af, st_d, scans_d = gain_drift(ts, Ac, cal, drift_dt, log)
    st.update(st_d, line_window_adc=float(line_window), corrections="thesis")
    scans.update(scans_d)
    cols = {"T_thesis": Te, "T_fit_weight": fit.astype(float), "T_valid": np.isfinite(Ac), "cal_event": cal}
    return Ac, Af, cols, st, scans


def gain_drift(ts, Ac, cal, drift_dt=-1.0, log=print):
    """Thesis ch. 3.5 gain-drift correction of (temperature-corrected) amplitudes Ac; drift_dt < 0: scan + fit (A.6).
    Returns (corrected amplitudes, stats, scans)."""
    scans = {}
    if drift_dt < 0:  # thesis eq. A.1: scan dt, fit R = a2/dt + a1 dt + a0, take its minimum
        rows = []
        for dt in DRIFT_DT_GRID:
            Ad, n_int = gain_drift_correct(ts, Ac, cal, dt)
            f, e = _fwhm_ev(Ad)
            rows.append((dt, f, e, n_int))
            log(f"  drift interval {dt:6.0f} s ({n_int} intervals): FWHM {f:.1f} ± {e:.1f} eV")
        d = np.array([(r[0], r[1]) for r in rows])
        a2, a1, a0 = np.linalg.lstsq(np.column_stack([1 / d[:, 0], d[:, 0], np.ones(len(d))]), d[:, 1], rcond=None)[0]
        if a1 > 0 and a2 > 0:
            drift_dt = float(np.sqrt(a2 / a1))
        else:
            drift_dt = float(min(rows, key=lambda r: r[1])[0])
        scans["drift"] = rows
        scans["drift_fit"] = (float(a2), float(a1), float(a0))
        log(f"drift fit R = {a2:.1f}/dt + {a1:.5f} dt + {a0:.1f} eV -> interval {drift_dt:.0f} s")
    Af, n_int = gain_drift_correct(ts, Ac, cal, drift_dt)
    st = dict(gain_drift_interval_s=float(drift_dt), gain_drift_n_intervals=int(n_int), n_cal_events=int(cal.sum()))
    return Af, st, scans


def gain_drift_figures(ts, Ac, Af, st, scans):
    """(name, figure) pairs: the interval scan with its fit, and the amplitude vs. time before/after."""
    out = []
    if "drift" in scans:
        d = np.array([r[:3] for r in scans["drift"]], float)
        a2, a1, a0 = scans["drift_fit"]
        xx = np.geomspace(d[:, 0].min(), d[:, 0].max(), 200)
        out.append(("thesis_gain_drift_scan", figure(
            [line(d[:, 0], d[:, 1], "after T + gain drift", mode="lines+markers",
                  error_y={"type": "data", "array": d[:, 2].tolist()}),
             line(xx, a2 / xx + a1 * xx + a0, "fit R = a2/dt + a1 dt + a0", dash="dash")],
            title=f"Gain drift: averaging interval scan (thesis eq. A.1) · chosen {st['gain_drift_interval_s']:.0f} s",
            x="Averaging interval dt (s)", y="FWHM at 122 keV (eV)", logx=True)))
    ok = np.isfinite(Af)
    m = float(np.nanmedian(Af))
    out.append(("thesis_amplitude_vs_time", figure(
        [points(ts[ok] / 60, Ac[ok], "temperature-corrected", size=2),
         points(ts[ok] / 60, Af[ok], "T + gain drift", size=2)],
        title="Corrected amplitude vs. time (thesis fig. 3.15), all traces with a temperature correction",
        x="Time since the start of the file (min)", y="Amplitude (ADC)",
        yaxis={"range": [m - 40, m + 40], "title": {"text": "Amplitude (ADC)"}})))
    return out
