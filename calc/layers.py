"""What the inlet jet does: the core solved layer by layer, each coolant layer with its own flow.

sizing.py treats all layers alike. Here every coolant layer exchanges heat with the one or two air layers it touches,
so the two outer layers and an uneven coolant flow are both seen.
"""
from math import pi, sqrt, tanh

import numpy as np
import sizing as S
from CoolProp.CoolProp import PropsSI

BORE = 0.020  # hose barb bore, USH-D04
FIRST_BORE = 0.016  # the first design, kept to show why the bore was widened
PORT_Y = 0.1717  # height of the inlet port on the tank, USH-D03


def layer_heights(g=S.G):
    """Mid-height of every coolant layer above the bottom of the core."""
    pitch = g["liq"]["h"] + g["air"]["h"] + 2 * g["t_sheet"]
    return np.array([g["t_side"] + g["liq"]["h"] / 2 + k * pitch for k in range(g["N_liq"])])


def port(rho, flow=None, bore=BORE):
    """Speed in the bore, its dynamic pressure, and the loss of both ports: all of it entering, half of it leaving."""
    v = (S.V_h if flow is None else flow) / (pi / 4 * bore**2)
    q = rho * v * v / 2
    return dict(v=v, dynamic=q, loss=1.5 * q)


def coolant_layer(m, props, g=S.G):
    return S.side(g["liq"], 1, g["W"], g["D"] - 2 * g["bar"], m, *props, k_fin=g["k"])


def split(total, extra, props, g=S.G):
    """Flow of each layer when some of them see `extra` pascals more at the inlet."""

    def flow(dp):
        lo, hi = 1e-7, total
        for _ in range(60):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if coolant_layer(mid, props, g)["dp"] < dp else (lo, mid)
        return lo

    a, b = -min(extra), 1e5
    for _ in range(60):
        c = (a + b) / 2
        a, b = (c, b) if sum(flow(max(c + e, 0)) if c + e > 0 else 0 for e in extra) < total else (a, c)
    return np.array([flow(c + e) if c + e > 0 else 0 for e in extra])


def solve(flows=None, g=S.G, n=40):
    """Heat rejected, W, and the outlet temperature of every coolant layer, °C. Fluid properties as in sizing.rate."""
    r = S.rate(g)
    Th, Tc = S.T_h_in - (S.T_h_in - 273.15 - r["To_h"]) / 2, (S.T_c_in + r["To_c"] + 273.15) / 2
    ph = [PropsSI(x, "T", Th, "P", S.P_h, S.GLY) for x in ("V", "C", "L", "D")]
    cpc = PropsSI("C", "T", Tc, "P", S.P_ATM, "Air")
    NL, NA = g["N_liq"], g["N_air"]
    m = np.full(NL, r["mh"] / NL) if flows is None else np.asarray(flows)
    air_half = r["cold"]["eta_o"] * r["cold"]["h"] * r["cold"]["A"] / NA / 2
    sheet = g["t_sheet"] / (g["k"] * (g["W"] - 2 * g["bar"]) * g["D"])
    U = np.zeros((NL, NA))
    for k in range(NL):
        s = coolant_layer(m[k], ph, g)
        if k in (0, NL - 1):  # the side plate is insulated, so one sheet serves the full fin height
            mh = sqrt(2 * s["h"] / (g["k"] * g["liq"]["t"]) * (1 + g["liq"]["t"] / g["liq"]["l"])) * s["hgap"]
            share = (1 - s["Af"] / s["A"] * (1 - tanh(mh) / mh)) * s["h"] * s["A"]
        else:
            share = s["eta_o"] * s["h"] * s["A"] / 2
        for a in (k - 1, k):
            if 0 <= a < NA:
                U[k, a] = 1 / (1 / share + sheet + 1 / air_half)
    # One cell of an n x n grid: all layers at once, mean temperatures, solved implicitly.
    ch, cc, u = m * ph[1] / n, np.full(NA, r["mc"] * cpc / NA / n), U / n**2
    N = NL + NA
    K = np.zeros((N, N))
    K[:NL, :NL], K[NL:, NL:] = np.diag(u.sum(1)), np.diag(u.sum(0))
    K[:NL, NL:], K[NL:, :NL] = -u, -u.T
    C = np.diag(np.concatenate([ch, cc]))
    step = np.linalg.solve(C + K / 2, C - K / 2)
    hot = np.full((n, NL), S.T_h_in - 273.15)
    cold = np.zeros((n, NA))
    for j in range(n):  # along the coolant
        t = np.full(NA, S.T_c_in - 273.15)
        for i in range(n):  # along the air
            out = step @ np.concatenate([hot[i], t])
            hot[i], t = out[:NL], out[NL:]
        cold[j] = t
    out = hot.mean(0)
    Q = float((m * ph[1] * (S.T_h_in - 273.15 - out)).sum())
    air = float(r["mc"] * cpc * (cold.mean() - (S.T_c_in - 273.15)))
    assert abs(Q - air) < 1e-6 * Q
    return dict(Q=Q, out=out, flows=m)


def jet(bore=BORE, g=S.G):
    """Worst case: the layers within one bore radius of the port axis see its whole dynamic pressure across their full width."""
    r = S.rate(g)
    Th = S.T_h_in - (S.T_h_in - 273.15 - r["To_h"]) / 2
    ph = [PropsSI(x, "T", Th, "P", S.P_h, S.GLY) for x in ("V", "C", "L", "D")]
    p = port(PropsSI("D", "T", S.T_h_in, "P", S.P_h, S.GLY), bore=bore)
    hit = np.abs(layer_heights(g) - PORT_Y) <= bore / 2 + g["liq"]["h"] / 2
    return p, hit, split(r["mh"], np.where(hit, p["dynamic"], 0.0), ph, g)


def formulas_off(bore=BORE, heat=0.8, friction=0.8):
    """Heat rejected, W, in the jet case when the fin formulas are wrong by these factors."""
    osf = S.osf

    def scaled(*args):
        j, f = osf(*args)
        return heat * j, friction * f

    S.osf = scaled
    try:
        return solve(jet(bore)[2])["Q"]
    finally:
        S.osf = osf


if __name__ == "__main__":
    r = S.rate()
    print(f"sizing.py, all layers alike        {r['Q']:7.0f} W")
    print(f"layer by layer, even flow          {solve()['Q']:7.0f} W")
    for name, bore in (("first design", FIRST_BORE), ("design", BORE), ("wider still", 0.025)):
        p, hit, flows = jet(bore)
        worst = solve(flows)
        print(f"\n{name}, {bore * 1000:.0f} mm bore")
        print(f"port: {p['v']:.2f} m/s, dynamic pressure {p['dynamic']:.0f} Pa, core loss {r['dp_liq']:.0f} Pa, both ports lose {p['loss']:.0f} Pa, together {r['dp_liq'] + p['loss']:.0f} Pa")
        print(f"jet on {hit.sum()} layers: they take {flows[hit].sum() / flows.sum():.0%} of the flow, {flows[hit].mean() / flows.mean():.1f} x the mean; the others {flows[~hit].mean() / flows.mean():.2f} x")
        print(f"layer by layer, jet                {worst['Q']:7.0f} W")
        print(f"the same, both formulas 20 % low   {formulas_off(bore):7.0f} W")
        print("coolant leaves the layers at", np.round(worst["out"], 1), "°C")
