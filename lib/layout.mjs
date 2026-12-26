// Deterministic 2D molecule layout from SMILES or V2000 Molfile, with automatic
// angular-bisector collision-free atom numbering (numAt), stereobonds, 1-WL
// symmetry orbits, chiral center detection, and optional OpenChemLib upgrade.
// Zero runtime dependencies; automatically uses `openchemlib` (BSD-3) if installed.
import { inspectMoleculeGraph } from './chemistry.mjs';

const ORGANIC_VAL = { B: 3, C: 4, N: 3, O: 2, P: 3, S: 2, F: 1, Cl: 1, Br: 1, I: 1, Si: 4 };

// ---------- 1. V2000 Molfile parser (zero-dep) ----------
export function parseMolfileV2000(molText, { numbering = null } = {}) {
  const lines = String(molText ?? '').replace(/\r\n/g, '\n').split('\n');
  if (lines.length < 4) throw new Error('Invalid V2000 Molfile: fewer than 4 lines');
  const counts = lines[3];
  const nAtoms = parseInt(counts.slice(0, 3), 10);
  const nBonds = parseInt(counts.slice(3, 6), 10);
  if (!Number.isInteger(nAtoms) || !Number.isInteger(nBonds) || nAtoms <= 0)
    throw new Error('Invalid V2000 counts line');

  const rawAtoms = [];
  for (let i = 0; i < nAtoms; i++) {
    const line = lines[4 + i] || '';
    const x = parseFloat(line.slice(0, 10));
    const y = -parseFloat(line.slice(10, 20)); // Molfile is Y-up; walkthrough SVG is Y-down.
    const el = line.slice(31, 34).trim() || 'C';
    rawAtoms.push({ idx: i, x: Number.isFinite(x) ? x : 0, y: Number.isFinite(y) ? y : 0, el });
  }
  const rawBonds = [];
  const STEREO = { 1: 'up', 6: 'down', 4: 'either' };
  for (let i = 0; i < nBonds; i++) {
    const line = lines[4 + nAtoms + i] || '';
    const a = parseInt(line.slice(0, 3), 10) - 1;
    const b = parseInt(line.slice(3, 6), 10) - 1;
    const type = parseInt(line.slice(6, 9), 10);
    const stereoCode = parseInt(line.slice(9, 12), 10);
    if (a < 0 || b < 0 || a >= nAtoms || b >= nAtoms || a === b) continue;
    const bond = { a, b, order: type === 4 ? 1 : Math.min(3, Math.max(1, type || 1)) };
    if (type === 4) bond.stereo = 'aromatic';
    else if (STEREO[stereoCode]) bond.stereo = STEREO[stereoCode];
    rawBonds.push(bond);
  }
  return finalizeMolecule(rawAtoms, rawBonds, { numbering });
}

// ---------- 2. Zero-dependency SMILES parser & 2D coordinate layout ----------
function parseSmilesGraph(smiles) {
  const s = String(smiles ?? '').trim();
  if (!s) throw new Error('Empty SMILES string');
  const atoms = [];
  const bonds = [];
  const stack = [];
  const rings = new Map();
  let prev = -1;
  let pendingOrder = 1;
  let pendingStereo = null;
  let i = 0;

  while (i < s.length) {
    const ch = s[i];
    if (ch === '(') {
      stack.push(prev);
      i++;
      continue;
    }
    if (ch === ')') {
      prev = stack.pop() ?? -1;
      i++;
      continue;
    }
    if (ch === '.') {
      prev = -1;
      pendingOrder = 1;
      pendingStereo = null;
      i++;
      continue;
    }
    if (ch === '-') {
      pendingOrder = 1;
      i++;
      continue;
    }
    if (ch === '=') {
      pendingOrder = 2;
      i++;
      continue;
    }
    if (ch === '#') {
      pendingOrder = 3;
      i++;
      continue;
    }
    if (ch === ':') {
      pendingOrder = 1;
      pendingStereo = 'aromatic';
      i++;
      continue;
    }
    if (ch === '/' || ch === '\\') {
      i++;
      continue;
    }
    // Ring closure digit(s)
    if (/[0-9]/.test(ch) || ch === '%') {
      let rnum;
      if (ch === '%') {
        rnum = s.slice(i + 1, i + 3);
        i += 3;
      } else {
        rnum = ch;
        i++;
      }
      if (rings.has(rnum)) {
        const open = rings.get(rnum);
        rings.delete(rnum);
        const order = Math.max(pendingOrder, open.order);
        const arom = open.aromatic && atoms[prev]?.aromatic && order === 1;
        bonds.push({ a: open.atom, b: prev, order, ...(arom ? { aromatic: true } : {}) });
      } else {
        rings.set(rnum, { atom: prev, order: pendingOrder, aromatic: !!atoms[prev]?.aromatic });
      }
      pendingOrder = 1;
      pendingStereo = null;
      continue;
    }
    // Atom token: bracketed or organic subset
    let el,
      aromatic = false,
      explicitH = null,
      chiral = null;
    if (ch === '[') {
      const close = s.indexOf(']', i);
      if (close < 0) throw new Error('Unclosed bracket in SMILES: ' + smiles);
      const inside = s.slice(i + 1, close);
      i = close + 1;
      const m = inside.match(/^(\d*)([A-Za-z][a-z]?)(@{1,2})?(H(\d*))?([+-]\d*|[+-]*)?$/);
      if (!m) throw new Error('Unsupported bracket atom in SMILES: [' + inside + ']');
      const rawEl = m[2];
      aromatic = rawEl === rawEl.toLowerCase() && rawEl.length === 1;
      el = aromatic ? rawEl.toUpperCase() : rawEl;
      chiral = m[3] || null;
      explicitH = m[4] ? (m[5] ? Number(m[5]) : 1) : 0;
    } else if (s.slice(i, i + 2) === 'Cl' || s.slice(i, i + 2) === 'Br' || s.slice(i, i + 2) === 'Si') {
      el = s.slice(i, i + 2);
      i += 2;
    } else if (/[BCNOPSFI]/.test(ch)) {
      el = ch;
      i++;
    } else if (/[bcnops]/.test(ch)) {
      el = ch.toUpperCase();
      aromatic = true;
      i++;
    } else {
      throw new Error(`Unexpected token "${ch}" at position ${i} in SMILES`);
    }
    const idx = atoms.length;
    atoms.push({ idx, el, aromatic, explicitH, chiral });
    if (prev >= 0) {
      const arom = aromatic && atoms[prev].aromatic && pendingOrder === 1;
      bonds.push({
        a: prev,
        b: idx,
        order: pendingOrder,
        ...(arom ? { aromatic: true } : {}),
        ...(pendingStereo ? { stereo: pendingStereo } : {}),
      });
    }
    prev = idx;
    pendingOrder = 1;
    pendingStereo = null;
  }
  if (rings.size) throw new Error('Unclosed ring(s) in SMILES: ' + [...rings.keys()].join(', '));

  // Simple Kekulization of aromatic bonds so valence checks match Kekule structures.
  kekulize(atoms, bonds);
  return { atoms, bonds };
}

function kekulize(atoms, bonds) {
  const aromBonds = bonds.filter(b => b.aromatic);
  if (!aromBonds.length) return;
  const aromAtoms = new Set();
  const deg = new Map();
  for (const b of aromBonds) {
    aromAtoms.add(b.a);
    aromAtoms.add(b.b);
    deg.set(b.a, (deg.get(b.a) || 0) + 1);
    deg.set(b.b, (deg.get(b.b) || 0) + 1);
  }
  // Atoms that must contribute a lone pair (e.g. pyrrole [nH], furan o, thiophene s) cannot take a double bond.
  const fixedSingle = new Set();
  for (const idx of aromAtoms) {
    const a = atoms[idx];
    if ((a.el === 'O' || a.el === 'S') || (a.el === 'N' && (a.explicitH ?? 0) >= 1)) fixedSingle.add(idx);
    // Also carbon with an existing exocyclic double bond (e.g. quinone/carbonyl)
    if (bonds.some(b => !b.aromatic && b.order === 2 && (b.a === idx || b.b === idx))) fixedSingle.add(idx);
  }
  const candidates = aromBonds.filter(b => !fixedSingle.has(b.a) && !fixedSingle.has(b.b));
  const target = [...aromAtoms].filter(idx => !fixedSingle.has(idx));
  const matched = new Set();
  const chosen = [];
  function backtrack(k) {
    if (matched.size === target.length) return true;
    // Find first unmatched target atom
    let u = -1;
    for (const t of target) {
      if (!matched.has(t)) {
        u = t;
        break;
      }
    }
    if (u < 0) return true;
    for (const b of candidates) {
      if (b.a !== u && b.b !== u) continue;
      const v = b.a === u ? b.b : b.a;
      if (matched.has(v)) continue;
      matched.add(u);
      matched.add(v);
      chosen.push(b);
      if (backtrack(k + 1)) return true;
      chosen.pop();
      matched.delete(u);
      matched.delete(v);
    }
    return false;
  }
  if (backtrack(0)) {
    for (const b of chosen) b.order = 2;
  } else {
    // Fallback greedy alternating matching
    const used = new Set();
    for (const b of candidates) {
      if (!used.has(b.a) && !used.has(b.b)) {
        b.order = 2;
        used.add(b.a);
        used.add(b.b);
      }
    }
  }
}

function findSmallRings(n, bonds) {
  const adj = Array.from({ length: n }, () => []);
  for (const b of bonds) {
    adj[b.a].push(b.b);
    adj[b.b].push(b.a);
  }
  const ringKeys = new Set();
  const rings = [];
  for (const b of bonds) {
    // Shortest path between b.a and b.b without using edge (b.a, b.b).
    const prev = new Int32Array(n).fill(-1);
    prev[b.a] = b.a;
    const q = [b.a];
    let found = false;
    for (let head = 0; head < q.length && !found; head++) {
      const u = q[head];
      for (const v of adj[u]) {
        if ((u === b.a && v === b.b) || (u === b.b && v === b.a)) continue;
        if (prev[v] !== -1) continue;
        prev[v] = u;
        if (v === b.b) {
          found = true;
          break;
        }
        q.push(v);
      }
    }
    if (!found) continue;
    const path = [b.b];
    let cur = b.b;
    while (cur !== b.a) {
      cur = prev[cur];
      path.push(cur);
    }
    if (path.length >= 3 && path.length <= 8) {
      const key = [...path].sort((x, y) => x - y).join(',');
      if (!ringKeys.has(key)) {
        ringKeys.add(key);
        rings.push(path);
      }
    }
  }
  rings.sort((a, b) => a.length - b.length);
  return { adj, rings };
}

function layoutGraph2D(atoms, bonds) {
  const n = atoms.length;
  const coords = Array(n).fill(null);
  const { adj, rings } = findSmallRings(n, bonds);
  const placedRings = new Set();

  // Place first ring centered at origin (flat-top orientation for 6-rings).
  function placeRingPolygon(ring, rIdx) {
    const k = ring.length;
    const R = 1 / (2 * Math.sin(Math.PI / k));
    const offset = k === 6 ? 0 : -Math.PI / 2;
    for (let i = 0; i < k; i++) {
      const ang = offset + (2 * Math.PI * i) / k;
      coords[ring[i]] = [R * Math.cos(ang), R * Math.sin(ang)];
    }
    placedRings.add(rIdx);
  }

  // Place a ring fused to an already-placed edge (u, v) on the exterior side.
  function placeFusedRing(ring, rIdx) {
    const k = ring.length;
    // Find consecutive pair (u, v) in ring that are both placed.
    let ei = -1;
    for (let i = 0; i < k; i++) {
      if (coords[ring[i]] && coords[ring[(i + 1) % k]]) {
        ei = i;
        break;
      }
    }
    if (ei < 0) return false;
    const u = ring[ei],
      v = ring[(ei + 1) % k];
    const [ux, uy] = coords[u],
      [vx, vy] = coords[v];
    const dx = vx - ux,
      dy = vy - uy,
      len = Math.hypot(dx, dy) || 1;
    const mx = (ux + vx) / 2,
      my = (uy + vy) / 2;
    const apothem = len / (2 * Math.tan(Math.PI / k));
    // Two candidate centers on either side of edge u-v; pick the one farthest from existing atoms.
    const nx = -dy / len,
      ny = dx / len;
    const c1 = [mx + nx * apothem, my + ny * apothem];
    const c2 = [mx - nx * apothem, my - ny * apothem];
    const placedPts = coords.filter(Boolean);
    const score = c =>
      placedPts.reduce((min, p) => Math.min(min, Math.hypot(p[0] - c[0], p[1] - c[1])), Infinity);
    const center = score(c1) >= score(c2) ? c1 : c2;
    const R = len / (2 * Math.sin(Math.PI / k));
    const angU = Math.atan2(uy - center[1], ux - center[0]);
    const angV = Math.atan2(vy - center[1], vx - center[0]);
    let step = angV - angU;
    while (step > Math.PI) step -= 2 * Math.PI;
    while (step < -Math.PI) step += 2 * Math.PI;
    const dir = step >= 0 ? 1 : -1;
    for (let t = 0; t < k; t++) {
      const idx = ring[(ei + t) % k];
      if (!coords[idx]) {
        const ang = angU + dir * ((2 * Math.PI * t) / k);
        coords[idx] = [center[0] + R * Math.cos(ang), center[1] + R * Math.sin(ang)];
      }
    }
    placedRings.add(rIdx);
    return true;
  }

  // Place all connected components (ring-first, then BFS substituents).
  const visited = new Set();
  let compOffsetX = 0;
  for (let start = 0; start < n; start++) {
    if (visited.has(start)) continue;
    // Collect component nodes.
    const comp = new Set([start]);
    const q0 = [start];
    for (let h = 0; h < q0.length; h++) {
      for (const v of adj[q0[h]]) {
        if (!comp.has(v)) {
          comp.add(v);
          q0.push(v);
        }
      }
    }
    for (const id of comp) visited.add(id);

    // Seed with largest ring in component, or start atom if acyclic.
    const compRings = rings.map((r, idx) => ({ r, idx })).filter(({ r }) => comp.has(r[0]));
    if (compRings.length) {
      const seed = compRings.sort((a, b) => b.r.length - a.r.length)[0];
      placeRingPolygon(seed.r, seed.idx);
      let progress = true;
      while (progress) {
        progress = false;
        for (const { r, idx } of compRings) {
          if (placedRings.has(idx)) continue;
          if (placeFusedRing(r, idx)) progress = true;
        }
      }
    } else {
      coords[start] = [0, 0];
    }

    // BFS place remaining acyclic atoms & non-fused spiro/bridged rings.
    const queue = [...comp].filter(id => coords[id]);
    for (let head = 0; head < queue.length; head++) {
      const u = queue[head];
      const unplaced = adj[u].filter(v => !coords[v]);
      if (!unplaced.length) continue;
      const [ux, uy] = coords[u];
      const placedNeighbors = adj[u].filter(v => coords[v]);

      // Determine outward preferred angle(s).
      let baseAng = 0;
      if (placedNeighbors.length === 1) {
        const [px, py] = coords[placedNeighbors[0]];
        const back = Math.atan2(py - uy, px - ux);
        baseAng = back + Math.PI;
      } else if (placedNeighbors.length >= 2) {
        let sx = 0,
          sy = 0;
        for (const p of placedNeighbors) {
          const [px, py] = coords[p];
          const l = Math.hypot(px - ux, py - uy) || 1;
          sx += (px - ux) / l;
          sy += (py - uy) / l;
        }
        baseAng = Math.atan2(-sy, -sx);
      }

      const spread = unplaced.length === 1 && placedNeighbors.length === 1 ? (head % 2 === 0 ? Math.PI / 6 : -Math.PI / 6) : 0;
      const k = unplaced.length;
      for (let j = 0; j < k; j++) {
        const v = unplaced[j];
        // Check if v is part of an unplaced ring (e.g. linked phenyl or spiro).
        const fan = k === 1 ? baseAng + spread : baseAng + ((j - (k - 1) / 2) * (Math.PI * 2)) / Math.max(3, k + 1);
        coords[v] = [ux + Math.cos(fan), uy + Math.sin(fan)];
        queue.push(v);
        // If v starts an unplaced ring, place that ring extending from u→v!
        const rEntry = compRings.find(({ r, idx }) => !placedRings.has(idx) && r.includes(v));
        if (rEntry) {
          const ring = rEntry.r;
          const pos = ring.indexOf(v);
          const rk = ring.length;
          const R = 1 / (2 * Math.sin(Math.PI / rk));
          const cx = coords[v][0] + Math.cos(fan) * R;
          const cy = coords[v][1] + Math.sin(fan) * R;
          const ang0 = Math.atan2(coords[v][1] - cy, coords[v][0] - cx);
          for (let t = 0; t < rk; t++) {
            const rid = ring[(pos + t) % rk];
            if (!coords[rid]) {
              const ang = ang0 + (2 * Math.PI * t) / rk;
              coords[rid] = [cx + R * Math.cos(ang), cy + R * Math.sin(ang)];
              queue.push(rid);
            }
          }
          placedRings.add(rEntry.idx);
        }
      }
    }

    // Shift component to avoid overlap with previous disconnected components.
    const xs = [...comp].map(id => coords[id][0]);
    const minX = Math.min(...xs),
      maxX = Math.max(...xs);
    if (compOffsetX > 0) {
      const shift = compOffsetX - minX + 1.8;
      for (const id of comp) coords[id][0] += shift;
      compOffsetX += maxX - minX + 1.8;
    } else {
      compOffsetX = maxX;
    }
  }

  return atoms.map((a, idx) => ({ ...a, x: coords[idx][0], y: coords[idx][1] }));
}

function finalizeMolecule(rawAtoms, rawBonds, { numbering = null } = {}) {
  // Normalize average bond length to 1.0 and center around (0, 0).
  let sumLen = 0,
    nLen = 0;
  for (const b of rawBonds) {
    const a = rawAtoms[b.a],
      c = rawAtoms[b.b];
    const l = Math.hypot(c.x - a.x, c.y - a.y);
    if (l > 1e-6) {
      sumLen += l;
      nLen++;
    }
  }
  const scale = nLen ? 1 / (sumLen / nLen) : 1;
  const cx = rawAtoms.reduce((s, a) => s + a.x, 0) / rawAtoms.length;
  const cy = rawAtoms.reduce((s, a) => s + a.y, 0) / rawAtoms.length;

  const bondOrder = new Array(rawAtoms.length).fill(0);
  const adj = Array.from({ length: rawAtoms.length }, () => []);
  for (const b of rawBonds) {
    bondOrder[b.a] += b.order || 1;
    bondOrder[b.b] += b.order || 1;
    adj[b.a].push(b.b);
    adj[b.b].push(b.a);
  }

  // Assign deterministic readable IDs (C1, C2..., O1, N1...).
  const elCount = {};
  const atomIds = rawAtoms.map(a => {
    const k = (elCount[a.el] = (elCount[a.el] || 0) + 1);
    return `${a.el}${k}`;
  });

  const atoms = rawAtoms.map((a, i) => {
    const x = +((a.x - cx) * scale).toFixed(3);
    const y = +((a.y - cy) * scale).toFixed(3);
    const val = ORGANIC_VAL[a.el] ?? null;
    const h = a.explicitH != null ? a.explicitH : val !== null ? Math.max(0, val - bondOrder[i]) : 0;
    const deg = adj[i].length;
    // Bare vertex for non-terminal carbons; explicit label for terminal CH3 and heteroatoms.
    let label = '';
    if (a.el !== 'C') {
      label = h === 0 ? a.el : h === 1 ? `${a.el}H` : `${a.el}H${h}`;
    } else if (deg <= 1) {
      label = h === 0 ? 'C' : h === 1 ? 'CH' : `CH${h}`;
    }
    const obj = { id: atomIds[i], x, y, label };
    if (a.el !== 'C' && !label) obj.el = a.el;
    // Collision-free angular bisector offset for atom numbering (numAt in px).
    const num = numbering?.[atomIds[i]] ?? numbering?.[i] ?? (a.el === 'C' ? String(i + 1) : undefined);
    if (num != null) {
      obj.num = String(num);
      let sx = 0,
        sy = 0;
      for (const nb of adj[i]) {
        const dx = (rawAtoms[nb].x - a.x) * scale,
          dy = (rawAtoms[nb].y - a.y) * scale,
          l = Math.hypot(dx, dy) || 1;
        sx += dx / l;
        sy += dy / l;
      }
      const mag = Math.hypot(sx, sy);
      const ux = mag > 0.15 ? -sx / mag : 0;
      const uy = mag > 0.15 ? -sy / mag : -1;
      obj.numAt = [+(ux * 13).toFixed(1), +(uy * 13).toFixed(1)];
    }
    return obj;
  });

  const bonds = rawBonds.map(b => ({
    a: atomIds[b.a],
    b: atomIds[b.b],
    ...(b.order && b.order !== 1 ? { order: b.order } : {}),
    ...(b.stereo ? { stereo: b.stereo } : {}),
  }));

  return { atoms, bonds };
}

// ---------- 3. Public layoutMolecule() with automatic OpenChemLib upgrade ----------
export async function layoutMolecule({ smiles = null, molfile = null, numbering = null } = {}) {
  let molecule;
  let engine = 'builtin-zero-dep';
  let diastereotopic = null;

  if (molfile) {
    molecule = parseMolfileV2000(molfile, { numbering });
  } else if (smiles) {
    // Try optional BSD-3-Clause OpenChemLib if user installed it locally.
    try {
      const ocl = await import('openchemlib');
      const Molecule = ocl.Molecule || ocl.default?.Molecule;
      if (Molecule) {
        const m = Molecule.fromSmiles(smiles);
        m.inventCoordinates();
        molecule = parseMolfileV2000(m.toMolfile(), { numbering });
        engine = 'openchemlib';
        try {
          m.addImplicitHydrogens();
          diastereotopic = {
            atomIds: m.getDiastereotopicAtomIDs(),
            uniqueEnvironments: new Set(m.getDiastereotopicAtomIDs()).size,
          };
        } catch {}
      }
    } catch {
      // Zero-dependency pure JS fallback.
    }
    if (!molecule) {
      const { atoms, bonds } = parseSmilesGraph(smiles);
      const positioned = layoutGraph2D(atoms, bonds);
      molecule = finalizeMolecule(positioned, bonds, { numbering });
    }
  } else {
    throw new Error('Supply either smiles or molfile');
  }

  const graph = inspectMoleculeGraph(molecule);
  return {
    engine,
    molecule,
    symmetry: {
      totalAtoms: molecule.atoms.length,
      carbonOrbits: graph.carbonOrbits,
      uniqueCarbonSignalsExpected: graph.carbonOrbits.length,
      stereocenters: graph.stereocenters,
      diastereotopicCH2: graph.diastereotopicCH2,
      ...(diastereotopic ? { openchemlibDiastereotopic: diastereotopic } : {}),
    },
  };
}
