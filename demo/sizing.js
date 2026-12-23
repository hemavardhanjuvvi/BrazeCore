// The same calculation as calc/sizing.py, small enough to run live in a page. Lengths in metres, temperatures in °C.
(function (root) {
  "use strict";
  const DESIGN = { W: 0.300, D: 0.084, Nair: 14, bar: 0.008, sheet: 0.0008, side: 0.003, k: 167, air: { p: 0.0025, h: 0.0100, t: 0.00015, l: 0.006 }, liq: { p: 0.0030, h: 0.0030, t: 0.00020, l: 0.006 } };
  const JOB = { air: 0.30, coolant: 15, hot: 65, cold: 35 }; // m³/s at inlet density, L/min, °C, °C
  const PORT = 0.020; // bore of the hose barbs. A port loses its dynamic pressure once entering and half of it leaving.
  const LIMITS = { heat: 5000, air: 200, liquid: 20e3, size: [0.500, 0.220, 0.090] };

  // Fluid properties: polynomials in (T - 50) / 50 fitted to CoolProp from 10 to 95 °C, V viscosity, C specific heat, L conductivity, D density.
  const GLYCOL = { V: [-6.39009327, -1.05617268, 0.332112285, -0.16467752], C: [3459.32295, 226.260862, -34.7530367, -4.56741686], L: [0.407691839, 0.0306427927, -0.000746514683, -0.000513590126], D: [1047.12761, -32.4113177, -4.05576337, 0.859554483] };
  const AIR = { V: [1.96352479e-05, 2.33437313e-06, -7.75157406e-08, 4.65572898e-09, -2.92690217e-10], C: [1007.43059, 2.75553228, 1.03194974, 0.019378685, -0.00387331119], L: [0.0280828635, 0.00362428466, -9.23730357e-05, 5.41874626e-06, -3.08259652e-07], D: [1.09248413, -0.169393268, 0.0263260585, -0.00410200966, 0.000640677385, -0.000100405237, 1.64211429e-05, -2.60692612e-06] };
  const poly = (c, T) => { const x = (T - 50) / 50; let y = 0; for (let i = c.length - 1; i >= 0; i--) y = y * x + c[i]; return y; };
  const glycol = (T) => ({ mu: Math.exp(poly(GLYCOL.V, T)), cp: poly(GLYCOL.C, T), k: poly(GLYCOL.L, T), rho: poly(GLYCOL.D, T) });
  const air = (T) => ({ mu: poly(AIR.V, T), cp: poly(AIR.C, T), k: poly(AIR.L, T), rho: poly(AIR.D, T) });

  // Manglik and Bergles (1995), offset strip fins.
  function osf(Re, s, h, t, l) {
    const a = s / h, d = t / l, g = t / s;
    return [0.6522 * Re ** -0.5403 * a ** -0.1541 * d ** 0.1499 * g ** -0.0678 * (1 + 5.269e-5 * Re ** 1.340 * a ** 0.504 * d ** 0.456 * g ** -1.055) ** 0.1,
      9.6243 * Re ** -0.7422 * a ** -0.1856 * d ** 0.3053 * g ** -0.2659 * (1 + 7.669e-8 * Re ** 4.429 * a ** 0.920 * d ** 3.767 * g ** 0.236) ** 0.1];
  }
  function side(fin, N, L, B, mdot, q, k, jk, fk) {
    const { p, h: H, t, l } = fin, s = p - t, h = H - t, n = B / p, Ac = N * n * s * h, Dh = 4 * s * h * l / (2 * (s * l + h * l + t * h) + t * s), A = 4 * Ac * L / Dh, Af = N * n * (L / l) * (2 * h * l + 2 * h * t + t * s);
    const G = mdot / Ac, Re = G * Dh / q.mu; let [j, f] = osf(Re, s, h, t, l); j *= jk; f *= fk;
    const hc = j * G * q.cp / (q.mu * q.cp / q.k) ** (2 / 3), m = Math.sqrt(2 * hc / (k * t) * (1 + t / l)), ef = Math.tanh(m * h / 2) / (m * h / 2), eo = 1 - Af / A * (1 - ef);
    return { Ac, Dh, A, G, Re, f, h: hc, m, gap: h, ef, eo, dp: 4 * f * L / Dh * G * G / (2 * q.rho) };
  }
  const height = (g) => g.Nair * g.air.h + (g.Nair + 1) * g.liq.h + 2 * g.Nair * g.sheet + 2 * g.side;

  // jk and fk scale heat transfer and friction, to ask what happens if the correlation is off.
  function rate(g = DESIGN, job = JOB, jk = 1, fk = 1) {
    const mh = glycol(job.hot).rho * job.coolant / 60000, mc = air(job.cold).rho * job.air; let hot = job.hot - 5, cold = job.cold + 15, r;
    for (let i = 0; i < 40; i++) {
      const ph = glycol((job.hot + hot) / 2), pc = air((job.cold + cold) / 2);
      const hs = side(g.liq, g.Nair + 1, g.W, g.D - 2 * g.bar, mh, ph, g.k, jk, fk), cs = side(g.air, g.Nair, g.D, g.W - 2 * g.bar, mc, pc, g.k, jk, fk);
      const Rh = 1 / (hs.eo * hs.h * hs.A), Rc = 1 / (cs.eo * cs.h * cs.A), Rw = g.sheet / (g.k * 2 * g.Nair * (g.W - 2 * g.bar) * g.D), UA = 1 / (Rh + Rc + Rw);
      const Ch = mh * ph.cp, Cc = mc * pc.cp, Cmin = Math.min(Ch, Cc), Cr = Cmin / Math.max(Ch, Cc), NTU = UA / Cmin, Q = (1 - Math.exp(NTU ** 0.22 / Cr * (Math.exp(-Cr * NTU ** 0.78) - 1))) * Cmin * (job.hot - job.cold);
      hot = job.hot - Q / Ch; cold = job.cold + Q / Cc; r = { Q, hot, cold, UA, Rh, Rc, Rw, Ch, Cc, hs, cs, rho: pc.rho };
    }
    const { cs } = r, H = height(g), sg = cs.Ac / (g.W * H), ri = air(job.cold).rho, ro = air(r.cold).rho, Kc = 0.42 * (1 - sg * sg) + 0.4, Ke = (1 - sg) ** 2;
    r.dpAir = cs.G ** 2 / (2 * ri) * ((Kc + 1 - sg * sg) + 2 * (ri / ro - 1) + 4 * cs.f * g.D / cs.Dh * ri / r.rho - (1 - sg * sg - Ke) * ri / ro);
    r.dpLiq = r.hs.dp; const v = job.coolant / 60000 / (Math.PI / 4 * PORT ** 2); r.dpPorts = 1.5 * glycol(job.hot).rho * v * v / 2; r.size = [g.W + 0.190, H, g.D]; r.H = H; return r;
  }

  // Local temperatures over one layer: coolant runs along x, air along z, neither mixes sideways.
  function field(r, job = JOB, n = 24) {
    const th = [], tc = [], K = r.UA / (n * n), ch = r.Ch / n, cc = r.Cc / n, air = new Array(n).fill(job.cold), a = K / (2 * ch), b = K / (2 * cc);
    for (let i = 0; i < n; i++) { let h = job.hot; th.push([]); tc.push([]); for (let j = 0; j < n; j++) { // i along the air, j along the coolant
      const c = air[j], d = (h - c) / (1 + a + b), h2 = h - 2 * a * d, c2 = c + 2 * b * d; th[i].push((h + h2) / 2); tc[i].push((c + c2) / 2); h = h2; air[j] = c2; } }
    const R = r.Rh + r.Rc + r.Rw, pick = (t, u, v) => { const x = Math.min(n - 1, Math.max(0, u * n - 0.5)), y = Math.min(n - 1, Math.max(0, v * n - 0.5)), i = Math.min(n - 2, Math.floor(y)), j = Math.min(n - 2, Math.floor(x)), p = x - j, q = y - i; return (t[i][j] * (1 - p) + t[i][j + 1] * p) * (1 - q) + (t[i + 1][j] * (1 - p) + t[i + 1][j + 1] * p) * q; };
    // u: 0 at the coolant inlet, 1 at its outlet. v: 0 where the air enters, 1 where it leaves.
    return { coolant: (u, v) => pick(th, u, v), air: (u, v) => pick(tc, u, v), wall: (u, v) => { const h = pick(th, u, v), c = pick(tc, u, v); return c + (h - c) * r.Rc / R; }, leaving: air.reduce((s, t) => s + t, 0) / n };
  }
  root.BrazeCore = { DESIGN, JOB, LIMITS, rate, field, height, glycol, air };
  if (typeof module !== "undefined") module.exports = root.BrazeCore;
})(typeof window === "undefined" ? globalThis : window);
