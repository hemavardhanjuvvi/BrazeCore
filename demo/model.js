// Builds the 3D model: tanks, hose barbs, plugs and rails come from the STEP file (parts.json), the core is rebuilt from the same dimensions as calc/sizing.py. Millimetres.
// x: coolant flow, inlet at +x. y: up the stack. z: air flow, inlet at +z.
"use strict";
class Buffer { // interleaved vertices plus indices, both growing
  constructor(stride) { this.s = stride; this.v = new Float32Array(stride * 4096); this.i = new Uint32Array(8192); this.nv = this.ni = 0; }
  vertex(a) { if ((this.nv + 1) * this.s > this.v.length) { const b = new Float32Array(this.v.length * 2); b.set(this.v); this.v = b; } this.v.set(a, this.nv * this.s); return this.nv++; }
  index(...a) { if (this.ni + a.length > this.i.length) { const b = new Uint32Array(this.i.length * 2); b.set(this.i); this.i = b; } for (const k of a) this.i[this.ni++] = k; }
}
class Model {
  constructor() { this.faces = new Buffer(13); this.lines = new Buffer(7); }
  point(p, off, n, col, t) { return this.faces.vertex([p[0], p[1], p[2], off[0], off[1], off[2], n[0], n[1], n[2], col[0], col[1], col[2], t]); }
  line(a, b, off, alpha = 1) { this.lines.index(this.lines.vertex([...a, ...off, alpha]), this.lines.vertex([...b, ...off, alpha])); }
  // A flat patch from corner o along u and v, cut into nu by nv so that temperature can vary over it.
  patch(o, u, v, nu, nv, n, off, col, temp) { const id = []; for (let i = 0; i <= nu; i++) for (let j = 0; j <= nv; j++) { const p = [0, 1, 2].map((k) => o[k] + u[k] * i / nu + v[k] * j / nv); id.push(this.point(p, off, n, col, temp ? temp(p) : -1)); }
    for (let i = 0; i < nu; i++) for (let j = 0; j < nv; j++) { const a = id[i * (nv + 1) + j], b = id[(i + 1) * (nv + 1) + j], c = id[(i + 1) * (nv + 1) + j + 1], d = id[i * (nv + 1) + j + 1]; this.faces.index(a, b, c, a, c, d); } }
  box(x0, x1, y0, y1, z0, z1, off, col, temp, cuts = [1, 1, 1], edge = 1) { const X = [x1 - x0, 0, 0], Y = [0, y1 - y0, 0], Z = [0, 0, z1 - z0], [a, b, c] = cuts;
    this.patch([x0, y1, z0], X, Z, a, c, [0, 1, 0], off, col, temp); this.patch([x0, y0, z0], X, Z, a, c, [0, -1, 0], off, col, temp); this.patch([x0, y0, z1], X, Y, a, b, [0, 0, 1], off, col, temp); this.patch([x0, y0, z0], X, Y, a, b, [0, 0, -1], off, col, temp); this.patch([x1, y0, z0], Z, Y, c, b, [1, 0, 0], off, col, temp); this.patch([x0, y0, z0], Z, Y, c, b, [-1, 0, 0], off, col, temp);
    if (edge) for (const [p, q] of [[y0, z0], [y0, z1], [y1, z0], [y1, z1]]) this.line([x0, p, q], [x1, p, q], off, edge); if (edge) for (const [p, q] of [[x0, z0], [x0, z1], [x1, z0], [x1, z1]]) this.line([p, y0, q], [p, y1, q], off, edge); if (edge) for (const [p, q] of [[x0, y0], [x0, y1], [x1, y0], [x1, y1]]) this.line([p, q, z0], [p, q, z1], off, edge); }
}
const METAL = { sheet: [0.74, 0.76, 0.79], bar: [0.60, 0.63, 0.67], fin: [0.80, 0.86, 0.90], tank: [0.72, 0.74, 0.77], rail: [0.36, 0.38, 0.45], barb: [0.24, 0.42, 0.78], plug: [0.86, 0.63, 0.20] };
const unpack = (text, Type) => new Type(Uint8Array.from(atob(text), (c) => c.charCodeAt(0)).buffer);
function readParts(json) { return { ...json, pos: unpack(json.pos, Int16Array), nor: unpack(json.nor, Int8Array), tri: unpack(json.tri, Uint16Array), line: unpack(json.line, Uint16Array) }; }

// heat: { wall(u, v), air(u, v), finAir, finLiq, scale(T) } gives metal temperatures as 0 to 1 of the colour scale.
function wholeUnit(g, parts, heat) {
  const m = new Model(), W = g.W * 1000, D = g.D * 1000, bar = g.bar * 1000, ts = g.sheet * 1000, td = g.side * 1000, ha = g.air.h * 1000, hl = g.liq.h * 1000, pa = g.air.p * 1000, pl = g.liq.p * 1000, N = g.Nair, H = N * ha + (N + 1) * hl + 2 * N * ts + 2 * td;
  const X = W / 2, Z = D / 2, u = (p) => 0.5 - p[0] / W, v = (p) => 0.5 - p[2] / D, wall = (p) => heat.scale(heat.wall(u(p), v(p))), airFin = (p) => { const a = heat.air(u(p), v(p)); return heat.scale(a + heat.finAir * (heat.wall(u(p), v(p)) - a)); };
  // Lifting the top layers off the stack, from the top down.
  const lift = { plate: [0, 104, 0], liquid: [0, 82, 0], sheet: [0, 62, 0], air: [0, 38, 0], under: [0, 16, 0] }, rest = [0, 0, 0], cut = [12, 1, 6];
  m.box(-X, X, 0, td, -Z, Z, rest, METAL.sheet, wall, cut); let y = td;
  for (let k = 0; k <= N; k++) {
    const top = k === N, a = top ? lift.liquid : rest, zl = Z - bar;
    m.box(-X, X, y, y + hl, zl, Z, a, METAL.bar, wall, [12, 1, 1]); m.box(-X, X, y, y + hl, -Z, -zl, a, METAL.bar, wall, [12, 1, 1]);
    const n = Math.floor((2 * zl - 0.2) / pl), z0 = -n * pl / 2; for (let i = 0; i <= n; i++) { const z = z0 + i * pl; m.patch([-X, y, z], [W, 0, 0], [0, hl, 0], 12, 1, [0, 0, 1], a, METAL.fin, wall); for (const s of [-X, X]) m.line([s, y, z], [s, y + hl, z], a, 0.45); if (i < n) { const h = i % 2 ? y + 0.1 : y + hl - 0.1; if (top || k === 0) m.patch([-X, h, z], [W, 0, 0], [0, 0, pl], 12, 1, [0, 1, 0], a, METAL.fin, wall); for (const s of [-X, X]) m.line([s, h, z], [s, h, z + pl], a, 0.45); } }
    y += hl; if (top) { m.box(-X, X, y, y + td, -Z, Z, lift.plate, METAL.sheet, wall, cut); break; }
    const last = k === N - 1; m.box(-X, X, y, y + ts, -Z, Z, last ? lift.under : rest, METAL.sheet, wall, cut, 0.8); y += ts;
    const b = last ? lift.air : rest, xa = X - bar; m.box(xa, X, y, y + ha, -Z, Z, b, METAL.bar, wall, [1, 1, 6]); m.box(-X, -xa, y, y + ha, -Z, Z, b, METAL.bar, wall, [1, 1, 6]);
    const q = Math.floor((2 * xa - 0.2) / pa), x0 = -q * pa / 2; for (let i = 0; i <= q; i++) { const x = x0 + i * pa; m.patch([x, y, -Z], [0, 0, D], [0, ha, 0], 4, 1, [1, 0, 0], b, METAL.fin, airFin); for (const s of [-Z, Z]) m.line([x, y, s], [x, y + ha, s], b, 0.4); if (i < q) { const h = i % 2 ? y + 0.08 : y + ha - 0.08; m.patch([x, h, -Z], [0, 0, D], [pa, 0, 0], 4, 1, [0, 1, 0], b, METAL.fin, wall); } }
    y += ha; m.box(-X, X, y, y + ts, -Z, Z, last ? lift.sheet : rest, METAL.sheet, wall, cut, 0.8); y += ts;
  }
  // The CAD parts are extrusions with their fittings near the ends, so another core size only moves the ends.
  const dx = (W - 300) / 2, dy = H - 213.4, { pos, nor, tri, line } = parts;
  for (const part of parts.parts) {
    const kind = { "USH-107": "tank", "USH-108": "barb", "USH-109": "plug", "USH-110": "rail" }[part.name], [first, count] = part.vert; let hi = -1e9; for (let i = first; i < first + count; i++) hi = Math.max(hi, pos[3 * i] / 100);
    let low = 1e9; for (let i = first; i < first + count; i++) low = Math.min(low, pos[3 * i + 1] / 100); const right = hi > 0, s = right ? 1 : -1, upper = low > 100;
    const off = kind === "tank" ? [s * 62, 0, 0] : kind === "barb" ? [s * 128, 0, 0] : kind === "plug" ? [s * 112, 0, 0] : [0, upper ? 132 : -38, 0], t = kind === "rail" ? -1 : heat.scale(right ? heat.hotIn : heat.hotOut), start = m.faces.nv, at = [];
    for (let i = first; i < first + count; i++) { const x = pos[3 * i] / 100, yy = pos[3 * i + 1] / 100, p = [x + (Math.abs(x) > 50 ? Math.sign(x) * dx : 0), yy + (yy > 106 ? dy : 0), pos[3 * i + 2] / 100]; at.push(p); m.point(p, off, [nor[3 * i] / 127, nor[3 * i + 1] / 127, nor[3 * i + 2] / 127], METAL[kind], t); }
    for (let i = part.tri[0]; i < part.tri[0] + part.tri[1]; i++) m.faces.index(tri[i] - first + start); for (let i = part.line[0]; i < part.line[0] + part.line[1]; i += 2) m.line(at[line[i] - first], at[line[i + 1] - first], off, 1);
  }
  return { ...m, H, W, D, middle: H / 2 };
}

// A patch of one cell with the real offset strip fins, thickness included.
function closeUp(g, heat, size = 30) {
  const m = new Model(), S = size / 2, ts = g.sheet * 1000, ha = g.air.h * 1000, hl = g.liq.h * 1000, off = [0, 0, 0], up = [0, 9, 0], wall = () => heat.scale(heat.mid.wall), th = g.air.t * 1000, tl = g.liq.t * 1000;
  const along = (p) => { const y = (p[1] - (hl + 2 * ts)) / ha - 0.5, k = heat.mh; return heat.scale(heat.mid.air + (heat.mid.wall - heat.mid.air) * Math.cosh(2 * k * Math.max(-0.5, Math.min(0.5, y))) / Math.cosh(k)); };
  const strips = (y, h, t, pitch, len, isAir) => { const rows = Math.round(size / len); for (let r = 0; r < rows; r++) { const from = -S + r * len, to = from + len, shift = (r % 2) * pitch / 2, put = (a, b, y0, y1, temp, n) => { a = Math.max(-S, a); b = Math.min(S, b); if (b - a < 1e-6) return; if (isAir) m.box(a, b, y0, y1, from, to, off, METAL.fin, temp, [1, n, 1], 0.55); else m.box(from, to, y0, y1, a, b, off, METAL.fin, temp, [1, n, 1], 0.55); };
    for (let i = -1; -S + i * pitch + shift < S; i++) { const c = -S + i * pitch + shift + pitch / 4; if (c > -S && c < S) put(c - t / 2, c + t / 2, y, y + h, isAir ? along : wall, isAir ? 8 : 1); const high = (i & 1) === 0; put(c + t / 2, c + pitch - t / 2, high ? y + h - t : y, high ? y + h : y + t, wall, 1); } } };
  m.box(-S, S, 0, ts, -S, S, off, METAL.sheet, wall); strips(ts, hl, tl, g.liq.p * 1000, g.liq.l * 1000, false); m.box(-S, S, ts + hl, 2 * ts + hl, -S, S, off, METAL.sheet, wall); strips(2 * ts + hl, ha, th, g.air.p * 1000, g.air.l * 1000, true); const y = 2 * ts + hl + ha; m.box(-S, S, y, y + ts, -S, S, up, METAL.sheet, wall);
  return { ...m, H: y + ts, W: size, D: size, middle: (y + 6) / 2 };
}
