"""Edits that had to wait until ml cp2k and ml dft had finished. Run once, with the measured total time as the argument (words, for README and all.py)."""
import sys
from pathlib import Path
R = Path("/Users/user45/Documents/mof-hmf"); spent = sys.argv[1]
def swap(p, pairs):
    p = R / p; s = p.read_text()
    for a, b in pairs:
        assert s.count(a) == 1, (p.name, s.count(a), a[:90]); s = s.replace(a, b)
    p.write_text(s)
swap("src/hmfscreen/dft.py", [
 ('''v = re.search(r"CP2K version (?:string:\\s+CP2K version )?([\\d.]+)", txt)
''', '''v = re.search(r"CP2K version (?:string:\\s+CP2K version )?([\\d.]+)", txt); w = re.search(r"^ CP2K +1(?: +[\\d.]+){4} +([\\d.]+) *$", txt, re.M)
'''),
 ('''version=v[1] if v else None)''', '''version=v[1] if v else None, wall_s=float(w[1]) if w else None)'''),
 ('''reason=None if done else "Time. One energy of ZIF-8 with one HMF, 153 atoms, took 267 s here, and a relaxation needs one at every step, for three structures per framework. Each framework has its command."''',
  '''reason=None if done else "Time. A relaxation needs an energy at every step, for three structures per framework. How long one energy takes is in results/ml_dft.json, under wall_s. Each framework has its command."'''),
])
swap("src/hmfscreen/node.py", [('''    first = [mu3[0]] + [m for k, m in enumerate(mu3) if k and edge < d[0, k] < 1.3 * edge]
''', '')])
swap("src/hmfscreen/validate.py", [('''slope, icpt = np.polyfit(C, C / Q, 1); ''', '''icpt = np.polyfit(C, C / Q, 1)[1]; ''')])
swap("src/hmfscreen/target.py", [('''    c = prov.cfg("target"); op = prov.cfg("operating")
''', '''    c = prov.cfg("target")
''')])
swap("src/hmfscreen/all.py", [('''the second takes about two hours, and new''', f'''the second takes {spent}, and new''')])
swap("README.md", [('''The second takes about two hours and resumes''', f'''The second takes {spent} and resumes''')])
swap("src/hmfscreen/report.py", [('''"ml_isotherms", "ml_dft", "literature"''', '''"ml_isotherms", "ml_geometries", "ml_dft", "literature"''')])
swap("src/hmfscreen/report_text.py", [
 ('''["DFT binding energies", "Not run", f"Inputs for {names(f'`{k}`' for k in D['dft']['frameworks'])} are ready. The three relaxations per framework would take days on this computer."],''', '''["DFT binding energies", "Not run", f"Inputs for {names(f'`{k}`' for k in D['dft']['frameworks'])} are ready. {dft_cost(D)}"],'''),
 ('''def uma_dft_short(d) -> str:
''', '''def dft_cost(D) -> str:
    """What a relaxation would take, from CP2K's time for one energy of a loaded framework and the steps UMA needed to settle HMF there."""
    n, w = zip(*((D["ml_geometries"][f"{h} HMF"]["steps"], D["ml_dft"]["runs"][f"{h}_HMF_complex"]["wall_s"]) for h in ("ZIF-8", "UiO-66"))); t = sorted(a * b / 3600 for a, b in zip(n, w)); m = [f"{x / 60:.0f}" for x in sorted(w)]
    return f"Each needs three relaxations, with one energy per step. One energy of HMF in ZIF-8 or UiO-66 took {m[0] if m[0] == m[1] else ' to '.join(m)} minutes here, and UMA needed {min(n)} and {max(n)} steps to settle HMF alone in the same rigid pores. At that rate the framework with HMF would take about {t[0]:.0f} to {t[1]:.0f} hours, and the empty one has to be relaxed as well."


def uma_dft_short(d) -> str:
'''),
])
swap("tests/test_dft.py", [('''

@pytest.mark.parametrize("bad",''', '''

def test_the_time_a_run_took_is_read_from_its_own_table():
    line = " CP2K                                 1  1.0    0.064    0.064  264.780  264.780\\n qs_energies                          1  2.0    0.003    0.003  263.732  263.732\\n"          # copied from the run of HMF in ZIF-8
    assert dft.parse(WATER + "\\n" + line)["wall_s"] == 264.78 and dft.parse(WATER)["wall_s"] is None


@pytest.mark.parametrize("bad",''')])
print("applied")
