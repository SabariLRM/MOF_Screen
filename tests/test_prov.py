import json, pytest
from hmfscreen import prov


def test_every_threshold_declares_an_admissible_kind():
    for name in prov.cfg("thresholds"): prov.threshold(name)


def test_every_stage_has_a_falsifier():
    assert all(s.get("claim") and s.get("falsified_if") for s in prov.cfg("stages").values())


@pytest.fixture
def root(tmp_path, monkeypatch):
    monkeypatch.setattr(prov, "ROOT", tmp_path); monkeypatch.setattr(prov, "cfg", lambda n: {"s0_target": {"falsified_if": "x"}})
    (tmp_path / "results").mkdir(); (tmp_path / "in.txt").write_text("a"); return tmp_path


def record(root, name, inputs, output):
    return prov.write_record(root / "results" / name, stage="s0_target", command="c", tool="t", tool_version="1", inputs=inputs, output=output)


def test_changed_input_makes_a_record_stale(root):
    record(root, "r.json", ["in.txt"], {"v": 1})
    assert prov.load("results/r.json") == {"v": 1}
    (root / "in.txt").write_text("b")
    with pytest.raises(prov.StaleRecord): prov.load("results/r.json")


def test_same_answer_again_does_not_make_downstream_stale(root):
    record(root, "a.json", ["in.txt"], {"v": 1}); record(root, "b.json", ["results/a.json"], {"w": 2})
    rec = json.loads((root / "results/a.json").read_text()); rec["written_at"] = "later"; (root / "results/a.json").write_text(json.dumps(rec))
    assert prov.load("results/b.json") == {"w": 2}
    record(root, "a.json", ["in.txt"], {"v": 3})
    with pytest.raises(prov.StaleRecord): prov.load("results/b.json")


def test_input_edited_during_a_stage_is_refused(root):
    h = prov.hashes(["in.txt"]); (root / "in.txt").write_text("edited mid-run")
    with pytest.raises(prov.StaleRecord): record(root, "r.json", h, {"v": 1})
    assert not (root / "results/r.json").exists()


def test_raw_output_round_trips_and_tampering_is_caught(root):
    raw = prov.keep_raw(root / "results/raw/x.gz", "RASPA said 1.0"); assert prov.read_raw(raw) == "RASPA said 1.0"
    (root / raw["path"]).write_bytes(b"other")
    with pytest.raises(prov.StaleRecord): prov.read_raw(raw)


def test_second_expensive_job_is_refused(root):
    with prov.exclusive("first"):
        with pytest.raises(SystemExit, match="first"):
            with prov.exclusive("second"): pass
    with prov.exclusive("third"): pass


def test_a_record_follows_only_the_entry_it_used(root):
    (root / "c.yaml").write_text("a: {value: 1, justification: why}\nb: {value: 2}\n"); record(root, "r.json", ["c.yaml#a"], {"v": 1})
    (root / "c.yaml").write_text("a: {value: 1, justification: better words}\nb: {value: 3}\n"); assert prov.load("results/r.json") == {"v": 1}
    (root / "c.yaml").write_text("a: {value: 9, justification: why}\nb: {value: 2}\n")
    with pytest.raises(prov.StaleRecord): prov.load("results/r.json")


def test_an_entry_of_a_list_is_found_by_its_name(root):
    (root / "l.yaml").write_text("R:\n- {name: a, v: {x: 1}}\n- {name: b, v: {x: 2}}\n"); one = prov.digest("l.yaml#R/b/v")
    (root / "l.yaml").write_text("R:\n- {name: new, v: {x: 7}}\n- {name: b, v: {x: 2}}\n"); assert prov.digest("l.yaml#R/b/v") == one
    (root / "l.yaml").write_text("R:\n- {name: b, v: {x: 3}}\n"); assert prov.digest("l.yaml#R/b/v") != one
