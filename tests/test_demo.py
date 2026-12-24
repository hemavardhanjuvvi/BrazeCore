"""The browser page repeats calc/sizing.py in JavaScript and draws the STEP model. Hold it to both."""

import base64
import copy
import json
import random
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).parent.parent
sys.path.insert(0, str(ROOT / "calc"))
import layers  # noqa: E402
import numpy as np  # noqa: E402
import sizing  # noqa: E402

node = shutil.which("node")
needs_node = pytest.mark.skipif(not node, reason="needs node")


def js(code, **data):
    head = f"const B=require({json.dumps(str(ROOT / 'demo/sizing.js'))}),D={json.dumps(data)};"
    run = subprocess.run([node, "-e", head + f"console.log(JSON.stringify((()=>{{{code}}})()))"], capture_output=True, text=True, check=True)
    return json.loads(run.stdout)


def test_design_point_is_the_one_in_the_readme():
    r = sizing.rate()
    assert (round(r["Q"], -2), round(r["dp_air"]), round(r["dp_liq"], -1)) == (5800, 167, 270)
    assert (round(r["To_h"], 1), round(r["To_c"], 1)) == (58.6, 51.8)


def test_rating_uses_the_design_it_is_given(monkeypatch):
    core = copy.deepcopy(sizing.G)
    core.update(N_air=20, N_liq=21, k=50.0)
    got = sizing.rate(core)
    assert got["H"] == pytest.approx(20 * 0.010 + 21 * 0.003 + 40 * 0.0008 + 2 * 0.003)
    assert layers.coolant_layer(0.02, [8.4e-4, 3520, 0.41, 1030], core)["eta_f"] < layers.coolant_layer(0.02, [8.4e-4, 3520, 0.41, 1030])["eta_f"]
    # Nothing may still be read from the default design.
    monkeypatch.setattr(sizing, "G", None)
    assert sizing.rate(core) == got


def test_macros_never_discard_unsaved_files():
    """Closing everything, unsaved work included, is only allowed after Ready() has found none."""
    for f in sorted((ROOT / "macros").glob("*.swb")):
        main = f.read_text().split("Sub main()")[1]
        assert main.index("If Not Ready() Then Exit Sub") < main.index("CloseAllDocuments True"), f.name


@needs_node
def test_page_agrees_with_python_over_the_whole_slider_range(monkeypatch):
    rng, cases = random.Random(4), []
    cases.append(dict(air=0.30, coolant=15, hot=65, cold=35, N=14, W=0.300, p=0.0025))
    for _ in range(80):
        cases.append(
            dict(
                air=rng.uniform(0.1, 0.5),
                coolant=rng.uniform(8, 30),
                hot=rng.uniform(55, 85),
                cold=rng.uniform(15, 45),
                N=rng.randint(8, 20),
                W=rng.uniform(0.2, 0.38),
                p=rng.uniform(0.0015, 0.0038),
            )
        )
    got = js(
        "return D.c.map(c=>{const g=structuredClone(B.DESIGN);g.Nair=c.N;g.W=c.W;g.air.p=c.p;const r=B.rate(g,c);return [r.Q,r.hot,r.cold,r.dpAir,r.dpLiq,r.UA,r.H,r.hs.Re,r.cs.Re]})",
        c=cases,
    )
    for c, g in zip(cases, got):
        core = copy.deepcopy(sizing.G)
        core.update(W=c["W"], N_air=c["N"], N_liq=c["N"] + 1)
        core["air"]["p"] = c["p"]
        monkeypatch.setattr(sizing, "T_h_in", c["hot"] + 273.15)
        monkeypatch.setattr(sizing, "T_c_in", c["cold"] + 273.15)
        monkeypatch.setattr(sizing, "V_h", c["coolant"] / 60000)
        monkeypatch.setattr(sizing, "V_c", c["air"])
        r = sizing.rate(core)
        want = [r["Q"], r["To_h"], r["To_c"], r["dp_air"], r["dp_liq"], r["UA"], r["H"], r["hot"]["Re"], r["cold"]["Re"]]
        assert g == pytest.approx(want, rel=1e-6)


@needs_node
def test_temperature_field_carries_the_same_heat():
    """The colours come from a grid. Its mean outlet should match the effectiveness formula, which is itself an approximation."""
    r, leaving, corner = js(
        "const r=B.rate(),f=B.field(r);return [r.cold,f.leaving,[f.coolant(0,0),f.coolant(1,0),f.air(0,1),f.air(0,0),f.wall(.5,.5),f.coolant(.5,.5),f.air(.5,.5)]]"
    )
    assert leaving == pytest.approx(r, abs=0.4)
    hot, cooled, warmed, cold, wall, h, c = corner
    assert hot > cooled and warmed > cold and h > wall > c


def test_mesh_has_the_size_of_the_cad_parts():
    m = json.loads((ROOT / "demo/parts.json").read_text())
    raw = base64.b64decode(m["pos"])
    pos = [int.from_bytes(raw[i : i + 2], "little", signed=True) / 100 for i in range(0, len(raw), 2)]
    lo, hi = [min(pos[k::3]) for k in range(3)], [max(pos[k::3]) for k in range(3)]
    assert [len(m["parts"]), hi[0] - lo[0], hi[2] - lo[2]] == [8, 490, 84]
    tank = next(p for p in m["parts"] if p["name"] == "USH-107")
    y = pos[3 * tank["vert"][0] + 1 : 3 * sum(tank["vert"]) : 3]
    assert max(y) - min(y) == pytest.approx(sizing.geom() * 1000, abs=0.02)


def test_layer_by_layer_model_confirms_the_sizing():
    even = layers.solve()
    assert even["Q"] == pytest.approx(sizing.rate()["Q"], rel=0.005)
    assert layers.solve(n=80)["Q"] == pytest.approx(even["Q"], rel=1e-4)
    assert even["out"] == pytest.approx(even["out"][::-1])  # the stack is symmetric
    assert even["out"][0] > even["out"][7]  # an outer layer has air on one side only


def test_inlet_jet_is_the_one_described_in_the_readme():
    p, hit, flows = layers.jet()
    assert flows.sum() == pytest.approx(sizing.rate()["mh"], rel=1e-6)
    assert (round(p["v"], 2), round(p["dynamic"], -1), hit.sum()) == (0.80, 330, 2)
    assert flows[hit].sum() / flows.sum() == pytest.approx(0.24, abs=0.005)
    assert layers.solve(flows)["Q"] == pytest.approx(5760, abs=10)
    assert layers.formulas_off() == pytest.approx(5090, abs=10)
    assert layers.formulas_off() > sizing.Q_REQ
    assert np.ptp(layers.split(0.2593, np.zeros(15), [8.4e-4, 3520, 0.41, 1030])) < 1e-9  # no jet, no difference


def test_first_design_with_the_16_mm_bore_misses_the_heat():
    p, hit, flows = layers.jet(layers.FIRST_BORE)
    assert (round(p["v"], 2), round(p["dynamic"], -1), hit.sum()) == (1.24, 800, 2)
    assert flows[hit].sum() / flows.sum() == pytest.approx(0.37, abs=0.005)
    assert layers.solve(flows)["Q"] == pytest.approx(5630, abs=10)
    assert layers.formulas_off(layers.FIRST_BORE) == pytest.approx(4940, abs=10)
    assert layers.formulas_off(layers.FIRST_BORE) < sizing.Q_REQ


@needs_node
def test_page_adds_the_same_port_loss():
    assert js("return B.rate().dpPorts") == pytest.approx(layers.jet()[0]["loss"], rel=1e-6)
