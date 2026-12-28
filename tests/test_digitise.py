import json
import numpy as np
from PIL import Image, ImageDraw
from hmfscreen import digitise as d, prov


def test_markers_come_back_within_the_stated_reading_error():
    """Discs drawn at known values, with a line through them as in the papers' plots."""
    true = [(0.5, 40), (2, 110), (4.5, 160), (8, 185)]; px = lambda x, y: (100 + 80 * x, 900 - 4 * y); im = Image.new("RGB", (1000, 1000), "white"); c = ImageDraw.Draw(im); c.line([px(*p) for p in true], fill=d.RED, width=2)
    for p in true: x, y = px(*p); c.ellipse([x - 10, y - 10, x + 10, y + 10], fill=d.RED)
    got = d.markers(np.asarray(im), d.RED, ((100, 0), (900, 10)), ((900, 0), (100, 200))); assert len(got) == 4
    for (x, y), g in zip(true, got): assert abs(g["x"] - x) <= g["dx"] and abs(g["y"] - y) <= g["dy"]


def test_a_fit_gives_back_its_own_parameters():
    p = [dict(x=c, y=210 * 3 * c / (1 + 3 * c)) for c in (0.05, 0.2, 0.6, 1.5, 4)]
    for linear in (True, False): f = d.langmuir(p, linear); assert abs(f["q_max"] - 210) < 1e-3 and abs(f["K"] - 3) < 1e-4


def test_the_zif_points_give_back_what_the_paper_prints():
    """The points were read from Fig. 3a. The largest uptakes and the fits are printed in the text."""
    z = json.loads((prov.ROOT / "data/digitised.json").read_text())["zifs"]
    for n, c in z["check"].items():
        a, b = c["from_these_points"], c["printed"]; dy = z["frameworks"][n]["25 C"]["points"][0]["dy"]
        assert abs(a["largest_mg_g"] - b["largest_mg_g"]) < 2 * dy and 1 < a["K_L_per_mg"] / b["K_L_per_mg"] < 1.2 and abs(a["R2"] - b["R2"]) < 0.01
