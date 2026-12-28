"""Data points read from the plots of published papers: bin/run.py digitise FOLDER

Some isotherms are published only as a figure. A point is the centroid of a marker, found by
its colour and converted with the pixel positions of the axis ticks. The papers are not copied
into the project; the output names each file and its hash, and gives the reading error as one
pixel plus a tenth of the marker's width. Where a paper also prints a fit, the fit is repeated
on the points read here, so a misread axis would show.
"""
from __future__ import annotations
import io, json, subprocess, sys, tempfile, zipfile
from pathlib import Path
import numpy as np
from PIL import Image
from scipy import ndimage as nd
from . import prov

Image.MAX_IMAGE_PIXELS = None
OUT = prov.ROOT / "data/digitised.json"
NU, AL, ZIF = "manuscript_0830myv.pdf", "am-2026-13523w_si_001.docx", "1-s2.0-S0009250914003625-main.pdf"
BLUE, PURPLE, GREEN, RED, ORANGE = (0, 104, 172), (98, 0, 138), (0, 150, 0), (255, 0, 0), (255, 145, 40)


def pdf_strips(path, page, first, n):
    """Images first..first+n-1 of a page, stacked: the journal cut each figure into strips."""
    with tempfile.TemporaryDirectory() as d:
        subprocess.run(["pdfimages", "-png", "-f", str(page), "-l", str(page), str(path), d + "/i"], check=True, capture_output=True)
        f = [Image.open(x).convert("RGB") for x in sorted(Path(d).glob("*.png"))][first:first + n]
        return np.vstack([np.asarray(i) for i in f])


def word_image(path, k):
    with zipfile.ZipFile(path) as z: return np.asarray(Image.open(io.BytesIO(z.read(f"word/media/image{k}.tif"))).convert("RGB"))


def markers(a, rgb, x, y, box=None, keep=lambda X, Y: True, tol=45, opening=3, closing=0):
    """x, y: ((pixel, value), (pixel, value)) for two ticks of each axis."""
    X = lambda p: x[0][1] + (p - x[0][0]) * (x[1][1] - x[0][1]) / (x[1][0] - x[0][0]); Y = lambda p: y[0][1] + (p - y[0][0]) * (y[1][1] - y[0][1]) / (y[1][0] - y[0][0])
    m = np.abs(a.astype(int) - rgb).max(-1) < tol
    if closing: m = nd.binary_closing(m, iterations=closing)          # a fitted curve drawn over a marker cuts it in two
    m = nd.binary_opening(m, iterations=opening); c0, c1, r0, r1 = box or (x[0][0], a.shape[1], 0, y[0][0])
    lab, n = nd.label(m); out = []
    for i, s in enumerate(nd.find_objects(lab), 1):
        r, c = nd.center_of_mass(lab[s] == i); r += s[0].start; c += s[1].start; w = s[1].stop - s[1].start
        if c0 - w <= c <= c1 and r0 <= r <= r1 + w and keep(X(c), Y(r)): out.append(dict(x=round(float(X(c)), 5), y=round(float(Y(r)), 2), dx=round(abs(X(1 + w / 10) - X(0)), 5), dy=round(abs(Y(1 + w / 10) - Y(0)), 2)))
    return sorted(out, key=lambda p: p["x"])


def langmuir(p, linear=False):
    """Plateau and constant; linear repeats the C/Q against C regression, otherwise least squares on Q."""
    C, Q = np.array([[i["x"], i["y"]] for i in p]).T
    s, i = np.polyfit(C, C / Q, 1)
    if linear: return dict(q_max=1 / s, K=s / i)
    from scipy.optimize import curve_fit
    (q, k), cov = curve_fit(lambda c, q, k: q * k * c / (1 + k * c), C, Q, p0=(1 / s, s / i)); e = np.sqrt(np.diag(cov))
    return dict(q_max=q, K=k, q_max_se=e[0], K_se=e[1], rms=float(np.sqrt(np.mean((q * k * C / (1 + k * C) - Q) ** 2))))


def nu1000(path):
    a, b = pdf_strips(path, 3, 0, 4), pdf_strips(path, 4, 0, 4); x = ((247.5, 0), (1432.5, 0.25))
    inset = lambda X, Y: not (0.12 < X < 0.24 and Y < 215)
    one = markers(a, RED, x, ((980, 0), (150, 300)), (247, 1432, 155, 980)); mix = markers(b, RED, x, ((982, 0), (151, 350)), (247, 1433, 155, 982), inset)
    fit = langmuir(one, True)
    return dict(units="x mol/L at equilibrium, y mg/g", temperature_K=297, single=one, with_equimolar_glucose_and_fructose=mix,
                check=dict(refit_of_these_points=fit, printed=dict(q_max=240, q_max_se=3, K=120, K_se=16), source="Table S1 and Fig. S1 of the SI, C/Q against C"))


def zifs(path):
    """Fig. 3a. The origin, where the three curves meet, is left out. Fig. 3b's regression is repeated on these points."""
    a = pdf_strips(path, 5, 0, 1); x, y = ((178.5, 0), (636.5, 100)), ((421, 0), (49, 500)); printed = {"ZIF-8": (3.33e-4, 0.9972, 465), "ZIF-90": (3.5e-5, 0.9749, 307), "ZIF-93": (7.1e-5, 0.9953, 279)}; out, check = {}, {}
    for n, c in (("ZIF-8", (0, 0, 133)), ("ZIF-90", RED), ("ZIF-93", (0, 0, 0))):
        p = markers(a, c, x, y, (170, 678, 54, 452), lambda X, Y: X > 0.6 and Y > 5 and not (X > 70 and Y < 200), tol=60); out[n] = {"25 C": dict(points=p)}; C, Q = np.array([[i["x"], i["y"]] for i in p]).T; f = langmuir(p, True)
        check[n] = dict(from_these_points=dict(K_L_per_mg=f["K"] / 1000, R2=float(np.corrcoef(C, C / Q)[0, 1] ** 2), largest_mg_g=float(Q.max())), printed=dict(zip(("K_L_per_mg", "R2", "largest_mg_g"), printed[n])))
    return dict(units="x g/L at equilibrium, y mg/g", caption="HMF alone in water, 25 C", frameworks=out, check=check)


def aluminium(path):
    a = word_image(path, 8); names = dict(A="MIL-53(Al)-FA", B="CAU-23(Al)", C="MIL-53(Al)-TDC", D="MIL-53(Al)-NDC", E="MIL-53(Al)-BPDC"); top = dict(A=400, B=650, C=800, D=650, E=450)
    at = dict(A=(825.5, 396, 2453), B=(4052.5, 396, 2453), C=(7279.5, 396, 2453), D=(2543, 3244.5, 5301.5), E=(5839, 3244.5, 5301.5)); out = {}
    for k, (L, T, B) in at.items():
        p = {t: markers(a, c, ((L, 0), (L + 2311, 20)), ((B, 0), (T, top[k])), (L + 60, L + 2400, T, B), lambda X, Y: X > 4 or Y < 0.6 * top[k], opening=8, closing=10) for t, c in ((25, BLUE), (45, PURPLE), (65, GREEN))}
        out[names[k]] = {f"{t} C": dict(points=v, langmuir=langmuir(v)) for t, v in p.items()}
    return dict(units="x g/L as the axis is labelled (Ce), y mg/g", caption="binary component isotherms; the SI names no second component, no dose and no contact time", note="A point hidden under another temperature's marker is left out, not guessed. The concentrations sit at 1, 2, 5, 10 and 20 g/L, which equilibrium values would not do by themselves: they may be starting concentrations, and then the true affinity is higher than this fit.", frameworks=out)


def runs(v) -> list:
    """Centres of the runs of consecutive pixels."""
    return [float(np.mean(x)) for x in np.split(v, np.flatnonzero(np.diff(v) > 4) + 1)] if len(v) else []


def kinetics(path):
    a = word_image(path, 7); dark = a.max(2) < 90; H, W = dark.shape; row, col = runs(np.flatnonzero(dark.sum(1) > 0.3 * W)), runs(np.flatnonzero(dark.sum(0) > 0.3 * H))
    x = runs(np.flatnonzero(dark[int(row[-1]) + 40, int(col[0]):int(col[-1])]) + int(col[0])); y = runs(np.flatnonzero(dark[int(row[0]):int(row[-1]), int(col[0]) - 40]) + int(row[0])); assert (len(x), len(y)) == (4, 4), (x, y)
    p = markers(a, (129, 156, 206), ((x[0], 0), (x[-1], 60)), ((y[-1], 0), (y[0], 450)), (x[0], x[-1] + 60, row[0], y[-1]), lambda X, Y: Y < 415, tol=40, opening=24)
    return dict(units="x min, y mg/g", caption="HMF on MIL-53(Al)-TDC without stirring, 25 C; the SI gives neither the concentration nor the dose", points=p)


COLUMNS = {13: ("MIL-53(Al)-FA", (20, 20, 20)), 14: ("CAU-23(Al)", (50, 40, 50)), 15: ("MIL-53(Al)-TDC", (80, 50, 50)), 16: ("MIL-53(Al)-NDC", (50, 50, 50)), 17: ("MIL-53(Al)-BPDC", (30, 20, 20))}      # image: (MOF, minutes between ticks in panels A, B and C)


def breakthrough(path):
    """Minutes until HMF leaves the column at 5% of its feed concentration: the star in each panel. The second star, further right, belongs to the legend."""
    out = {}
    for k, (name, step) in COLUMNS.items():
        a = word_image(path, k); dark = a.max(2) < 90; H, W = dark.shape; m = nd.binary_opening(np.abs(a.astype(int) - ORANGE).max(-1) < 45, iterations=2); star = [((q[1].start + q[1].stop) / 2, q[1].stop - q[1].start) for q in nd.find_objects(nd.label(m)[0])]
        base = int(runs(np.flatnonzero(dark.sum(1) > 0.25 * W))[-1]); c = runs(np.flatnonzero(dark.sum(0) > 0.12 * H)); assert len(c) == 6 and len(star) == 6, (k, c, star); t = {}
        for (L, R), dt, flow in zip(zip(c[::2], c[1::2]), step, ("0.2", "0.5", "1.0")):
            tick = [i + L - 40 for i in runs(np.flatnonzero(a[base + 28, int(L) - 40:int(R) + 40].max(-1) < 110))]; per = dt / float(np.median(np.diff(tick))); x, w = min(q for q in star if L - 60 < q[0] < R); t[flow] = dict(min=round((x - tick[0]) * per, 1), error_min=round((1 + w / 10) * per, 1))
        out[name] = t
    return dict(units="minutes at 5% of the feed concentration, by flow in mL/min", caption="fixed bed, HMF; the SI gives neither the bed's mass nor the feed concentration", frameworks=out)


def main(args):
    if not args: sys.exit("usage: bin/run.py digitise FOLDER_WITH_THE_PAPERS")
    d = Path(args[0]).expanduser(); src = {f: prov.sha256(d / f) for f in (NU, AL, ZIF)}
    out = dict(tool="hmfscreen.digitise", tool_version=prov.sha256(__file__)[:12], sources={NU: dict(sha256=src[NU], doi="10.1039/c6cc05864g", figures="Fig. 1a, Fig. 2a"), AL: dict(sha256=src[AL], doi="10.1021/acsami.6c13523", figures="Fig. S7, S8, S13 to S17"), ZIF: dict(sha256=src[ZIF], doi="10.1016/j.ces.2014.07.017", figures="Fig. 3a")},
               nu1000=nu1000(d / NU), zifs=zifs(d / ZIF), aluminium=aluminium(d / AL), aluminium_kinetics=kinetics(d / AL), aluminium_breakthrough=breakthrough(d / AL))
    prov.write_json(OUT, out); print(json.dumps(out["nu1000"]["check"], default=float)); print(json.dumps(out["zifs"]["check"], default=float)); print({k: [(p["x"], p["y"]) for p in v["25 C"]["points"]] for k, v in out["aluminium"]["frameworks"].items()}); print([(p["x"], p["y"]) for p in out["aluminium_kinetics"]["points"]]); print({k: [v["min"] for v in t.values()] for k, t in out["aluminium_breakthrough"]["frameworks"].items()})
