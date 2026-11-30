// Two-phase solver for the 3x3x3: Herbert Kociemba's algorithm, with phase-1 coordinates and move tables in the
// shape cubejs 1.3.2 uses (MIT, "Copyright (c) 2013-2017 Petri Lehtinen", "Copyright (c) 2018 Ludovic Fernandez"),
// and phase-2 pruning over the full corner permutation and the full UD-edge permutation. Every table is built at run
// time. The search counts nodes, never the clock, so two runs of the same input answer the same bytes.

import { BASIC, Cube } from './cube.mjs';

const FACT = [1, 1, 2, 6, 24, 120, 720, 5040];

/** Lehmer code of the first n entries of a (a permutation of 0..n-1). */
function permIndex(a, n) {
  let idx = 0;
  for (let i = 0; i < n; i++) {
    let c = 0;
    for (let j = i + 1; j < n; j++) if (a[j] < a[i]) c++;
    idx += c * FACT[n - 1 - i];
  }
  return idx;
}

/** Writes into out[0..n-1] the n-entry permutation whose Lehmer code is idx, over the values base..base+n-1. */
function permUnrank(idx, n, base, out) {
  const avail = new Array(n);
  for (let i = 0; i < n; i++) avail[i] = base + i;
  for (let i = 0; i < n; i++) {
    const f = FACT[n - 1 - i];
    const k = (idx / f) | 0;
    idx -= k * f;
    out[i] = avail[k];
    avail.splice(k, 1);
  }
  return out;
}

// ---------------------------------------------------------------- phase-1 coordinates (cubejs's)

const Cnk = (n, k) => {
  if (n < k) return 0;
  if (k > n / 2) k = n - k;
  let s = 1;
  for (let i = n, j = 1; i !== n - k; i--, j++) {
    s *= i;
    s /= j;
  }
  return s;
};
const factorial = (n) => {
  let r = 1;
  for (let i = 2; i <= n; i++) r *= i;
  return r;
};
const rotateLeft = (a, l, r) => {
  const t = a[l];
  for (let i = l; i < r; i++) a[i] = a[i + 1];
  a[r] = t;
};
const rotateRight = (a, l, r) => {
  const t = a[r];
  for (let i = r; i > l; i--) a[i] = a[i - 1];
  a[l] = t;
};

/** cubejs's permutationIndex: {get(cube), set(cube, index)} over the cubies start..end. */
function permutationIndex(corners, start, end, fromEnd = false) {
  const maxOur = end - start;
  const maxB = factorial(maxOur + 1);
  const maxAll = corners ? 7 : 11;
  const name = corners ? 'cp' : 'ep';
  const our = new Array(maxOur + 1).fill(0);
  return {
    set(cube, index) {
      for (let i = 0; i <= maxOur; i++) our[i] = i + start;
      let b = index % maxB;
      let a = (index / maxB) | 0;
      const perm = cube[name];
      for (let i = 0; i <= maxAll; i++) perm[i] = -1;
      for (let j = 1; j <= maxOur; j++) {
        let k = b % (j + 1);
        b = (b / (j + 1)) | 0;
        while (k > 0) {
          rotateRight(our, 0, j);
          k--;
        }
      }
      let x = maxOur;
      if (fromEnd) {
        for (let j = 0; j <= maxAll; j++) {
          const c = Cnk(maxAll - j, x + 1);
          if (a - c >= 0) {
            perm[j] = our[maxOur - x];
            a -= c;
            x--;
          }
        }
      } else {
        for (let j = maxAll; j >= 0; j--) {
          const c = Cnk(j, x + 1);
          if (a - c >= 0) {
            perm[j] = our[x];
            a -= c;
            x--;
          }
        }
      }
      return cube;
    },
    get(cube) {
      const perm = cube[name];
      for (let i = 0; i <= maxOur; i++) our[i] = -1;
      let a = 0;
      let b = 0;
      let x = 0;
      if (fromEnd) {
        for (let j = maxAll; j >= 0; j--) {
          if (start <= perm[j] && perm[j] <= end) {
            a += Cnk(maxAll - j, x + 1);
            our[maxOur - x] = perm[j];
            x++;
          }
        }
      } else {
        for (let j = 0; j <= maxAll; j++) {
          if (start <= perm[j] && perm[j] <= end) {
            a += Cnk(j, x + 1);
            our[x] = perm[j];
            x++;
          }
        }
      }
      for (let j = maxOur; j >= 0; j--) {
        let k = 0;
        while (our[j] !== start + j) {
          rotateLeft(our, 0, j);
          k++;
        }
        b = (j + 1) * b + k;
      }
      return a * maxB + b;
    },
  };
}

const COORD = {
  twist: {
    set(cube, twist) {
      let parity = 0;
      for (let i = 6; i >= 0; i--) {
        const ori = twist % 3;
        twist = (twist / 3) | 0;
        cube.co[i] = ori;
        parity += ori;
      }
      cube.co[7] = (3 - (parity % 3)) % 3;
      return cube;
    },
    get(cube) {
      let v = 0;
      for (let i = 0; i <= 6; i++) v = 3 * v + cube.co[i];
      return v;
    },
  },
  flip: {
    set(cube, flip) {
      let parity = 0;
      for (let i = 10; i >= 0; i--) {
        const ori = flip % 2;
        flip = (flip / 2) | 0;
        cube.eo[i] = ori;
        parity += ori;
      }
      cube.eo[11] = (2 - (parity % 2)) % 2;
      return cube;
    },
    get(cube) {
      let v = 0;
      for (let i = 0; i <= 10; i++) v = 2 * v + cube.eo[i];
      return v;
    },
  },
  FRtoBR: permutationIndex(false, 8, 11, true),
};

// ---------------------------------------------------------------- tables

const N_TWIST = 2187;
const N_FLIP = 2048;
const N_FRtoBR = 11880;
const N_SLICE1 = 495;
const N_SLICE2 = 24;
const N_CP = 40320;
const N_EP8 = 40320;

/** Phase 2's moves: U, U2, U', R2, F2, D, D2, D', L2, B2. */
const MOVES2 = [0, 1, 2, 4, 7, 9, 10, 11, 13, 16];

/** The moves allowed after a move of face f: no face twice running, opposite faces only in the order U D, R L, F B. */
const NEXT1 = Array.from({ length: 7 }, (_, last) => {
  const out = [];
  for (let face = 0; face < 6; face++) if (last === 6 || (face !== last && face !== last - 3)) for (let p = 0; p < 3; p++) out.push(face * 3 + p);
  return Int8Array.from(out);
});
/** Indices into MOVES2 of the phase-2 moves allowed after a move of face `last`, under the same canonical order. */
const NEXT2 = Array.from({ length: 7 }, (_, last) => {
  const out = [];
  for (let j = 0; j < MOVES2.length; j++) {
    const face = (MOVES2[j] / 3) | 0;
    if (last === 6 || (face !== last && face !== last - 3)) out.push(j);
  }
  return Uint8Array.from(out);
});
/** Phase 2 may open on any of its moves: one sharing a face with the phase-1 end is merged by cleanup(). */
const FIRST2 = Uint8Array.from({ length: 10 }, (_, j) => j);

const T = { ready: false };

function moveTable(corners, coord, size, moves) {
  const table = new Int32Array(size * moves.length);
  const cube = new Cube();
  const apply = corners ? 'cornerMultiply' : 'edgeMultiply';
  for (let i = 0; i < size; i++) {
    COORD[coord].set(cube, i);
    for (let j = 0; j < moves.length; j++) {
      const m = moves[j];
      const face = BASIC[(m / 3) | 0];
      const forward = (m % 3) + 1;
      for (let k = 0; k < forward; k++) cube[apply](face);
      table[i * moves.length + j] = COORD[coord].get(cube);
      for (let k = 0; k < 4 - forward; k++) cube[apply](face);
    }
  }
  return table;
}

/** Breadth-first distances over `size` states; next(i, m) gives the state a move takes state i to. */
function bfs(size, next, moves) {
  const table = new Uint8Array(size).fill(255);
  table[0] = 0;
  let frontier = new Int32Array(size);
  let spare = new Int32Array(size);
  frontier[0] = 0;
  let len = 1;
  for (let depth = 1; len > 0; depth++) {
    let nlen = 0;
    for (let k = 0; k < len; k++) {
      const i = frontier[k];
      for (let mi = 0; mi < moves.length; mi++) {
        const j = next(i, mi);
        if (table[j] === 255) {
          table[j] = depth;
          spare[nlen++] = j;
        }
      }
    }
    const tmp = frontier;
    frontier = spare;
    spare = tmp;
    len = nlen;
  }
  return table;
}

export function init() {
  if (T.ready) return;
  const all = Array.from({ length: 18 }, (_, m) => m);
  T.twist = moveTable(true, 'twist', N_TWIST, all);
  T.flip = moveTable(false, 'flip', N_FLIP, all);
  T.FRtoBR = moveTable(false, 'FRtoBR', N_FRtoBR, all);

  T.sliceTwist = bfs(N_SLICE1 * N_TWIST, (i, m) => {
    const slice = (i % N_SLICE1);
    const twist = (i / N_SLICE1) | 0;
    return T.twist[twist * 18 + m] * N_SLICE1 + ((T.FRtoBR[slice * 24 * 18 + m] / 24) | 0);
  }, all);
  T.sliceFlip = bfs(N_SLICE1 * N_FLIP, (i, m) => {
    const slice = (i % N_SLICE1);
    const flip = (i / N_SLICE1) | 0;
    return T.flip[flip * 18 + m] * N_SLICE1 + ((T.FRtoBR[slice * 24 * 18 + m] / 24) | 0);
  }, all);

  // Phase-2 move tables over the full corner permutation, the full UD-edge permutation and the slice permutation.
  T.cpMove = new Uint16Array(N_CP * 10);
  T.ep8Move = new Uint16Array(N_EP8 * 10);
  T.spMove = new Uint8Array(N_SLICE2 * 10);
  const cube = new Cube();
  const resetCorners = (idx) => {
    permUnrank(idx, 8, 0, cube.cp);
    for (let k = 0; k < 8; k++) cube.co[k] = 0;
  };
  const resetEdges = (e8, sp) => {
    permUnrank(e8, 8, 0, cube.ep);
    for (let k = 0; k < 12; k++) cube.eo[k] = 0;
    const tail = new Array(4);
    permUnrank(sp, 4, 0, tail);
    for (let k = 0; k < 4; k++) cube.ep[8 + k] = 8 + tail[k];
  };
  for (let i = 0; i < N_CP; i++) {
    for (let j = 0; j < 10; j++) {
      resetCorners(i);
      cube.turn(MOVES2[j]);
      T.cpMove[i * 10 + j] = permIndex(cube.cp, 8);
    }
  }
  for (let i = 0; i < N_EP8; i++) {
    for (let j = 0; j < 10; j++) {
      resetEdges(i, 0);
      cube.turn(MOVES2[j]);
      T.ep8Move[i * 10 + j] = permIndex(cube.ep, 8);
    }
  }
  const spTail = new Array(4);
  for (let i = 0; i < N_SLICE2; i++) {
    for (let j = 0; j < 10; j++) {
      permUnrank(i, 4, 0, spTail);
      resetEdges(0, i);
      cube.turn(MOVES2[j]);
      const now = new Array(4);
      for (let k = 0; k < 4; k++) now[k] = cube.ep[8 + k] - 8;
      T.spMove[i * 10 + j] = permIndex(now, 4);
    }
  }

  T.cpSp = bfs(N_CP * N_SLICE2, (i, m) => {
    const cp = (i / N_SLICE2) | 0;
    const sp = i % N_SLICE2;
    return T.cpMove[cp * 10 + m] * N_SLICE2 + T.spMove[sp * 10 + m];
  }, MOVES2);
  T.ep8Sp = bfs(N_EP8 * N_SLICE2, (i, m) => {
    const e8 = (i / N_SLICE2) | 0;
    const sp = i % N_SLICE2;
    return T.ep8Move[e8 * 10 + m] * N_SLICE2 + T.spMove[sp * 10 + m];
  }, MOVES2);

  T.ready = true;
}

// ---------------------------------------------------------------- cleanup

const faceOf = (m) => (m / 3) | 0;
const opposite = (face) => (face + 3) % 6;
const inverse = (m) => (m % 3 === 1 ? m : m % 3 === 0 ? m + 2 : m - 2);

/** Rewrites a solution into a shorter or equal one by merging same-face moves and cancelling across opposite faces. */
export function cleanup(moves) {
  let out = moves.slice();
  let changed = true;
  while (changed) {
    changed = false;
    for (let i = 0; i < out.length - 1; i++) {
      if (faceOf(out[i]) === faceOf(out[i + 1])) {
        const q = ((out[i] % 3 === 1 ? 2 : out[i] % 3 === 0 ? 1 : 3) + (out[i + 1] % 3 === 1 ? 2 : out[i + 1] % 3 === 0 ? 1 : 3)) % 4;
        const face = faceOf(out[i]);
        if (q === 0) out.splice(i, 2);
        else out.splice(i, 2, face * 3 + (q === 2 ? 1 : q === 1 ? 0 : 2));
        changed = true;
        break;
      }
      if (i + 2 < out.length && faceOf(out[i]) === faceOf(out[i + 2]) && faceOf(out[i]) !== faceOf(out[i + 1]) && faceOf(out[i + 1]) === opposite(faceOf(out[i]))) {
        // A B A  with A and B on opposite faces  ==  A2 B  (they commute).
        const a = out[i];
        const b = out[i + 1];
        const a2 = faceOf(a) * 3 + 1;
        out.splice(i, 3, a2, b);
        changed = true;
        break;
      }
      if (i + 2 < out.length && out[i] === inverse(out[i + 2]) && faceOf(out[i + 1]) === opposite(faceOf(out[i]))) {
        // A B A'  ==  B  (they commute).
        out.splice(i, 3, out[i + 1]);
        changed = true;
        break;
      }
    }
  }
  return out;
}

// ---------------------------------------------------------------- the search

/**
 * The shortest solution the search finds for `cube` within `budget` search nodes, starting from solutions of at most
 * `maxLength` moves. {moves, nodes}.
 */
export function solve(cube, { maxLength = 22, budget = 12_000_000 } = {}) {
  init();
  const base = cube.clone();
  const flip0 = COORD.flip.get(cube);
  const twist0 = COORD.twist.get(cube);
  const frtobr0 = COORD.FRtoBR.get(cube);
  const slice0 = (frtobr0 / 24) | 0;

  const path = new Int8Array(40);
  const p2path = new Int8Array(40);
  let best = null;
  let bestLen = maxLength + 1;
  let spent = 0;
  let stop = false;

  const dist1 = (flip, twist, slice) =>
    Math.max(T.sliceFlip[N_SLICE1 * flip + slice], T.sliceTwist[N_SLICE1 * twist + slice]);
  const dist2 = (cp, ep8, sp) =>
    Math.max(T.cpSp[cp * N_SLICE2 + sp], T.ep8Sp[ep8 * N_SLICE2 + sp]);

  function phase2(depth, togo, cp, ep8, sp, last) {
    if (++spent >= budget) {
      stop = true;
      return false;
    }
    if (cp === 0 && ep8 === 0 && sp === 0) return togo === 0;
    if (togo === 0) return false;
    if (dist2(cp, ep8, sp) > togo) return false;
    const next = depth === 0 ? FIRST2 : NEXT2[last];
    for (let k = 0; k < next.length; k++) {
      const j = next[k];
      p2path[depth] = MOVES2[j];
      if (phase2(depth + 1, togo - 1, T.cpMove[cp * 10 + j], T.ep8Move[ep8 * 10 + j], T.spMove[sp * 10 + j], (MOVES2[j] / 3) | 0)) return true;
      if (stop) return false;
    }
    return false;
  }

  const work = base.clone();

  function phase1(depth, togo, flip, twist, slice, last) {
    if (++spent >= budget) {
      stop = true;
      return;
    }
    if (togo === 0) {
      if (dist1(flip, twist, slice) !== 0) return;
      // The phase-1 path is a solution to the subgroup; finish it in phase 2.
      work.cp = base.cp.slice();
      work.ep = base.ep.slice();
      work.co = base.co.slice();
      work.eo = base.eo.slice();
      for (let i = 0; i < depth; i++) work.turn(path[i]);
      const cp = permIndex(work.cp, 8);
      const ep8 = permIndex(work.ep, 8);
      const tail = [work.ep[8] - 8, work.ep[9] - 8, work.ep[10] - 8, work.ep[11] - 8];
      const sp = permIndex(tail, 4);
      const lastFace = depth === 0 ? 6 : faceOf(path[depth - 1]);
      for (let d2 = dist2(cp, ep8, sp); depth + d2 < bestLen; d2++) {
        if (phase2(0, d2, cp, ep8, sp, lastFace)) {
          const out = [];
          for (let i = 0; i < depth; i++) out.push(path[i]);
          for (let i = 0; i < d2; i++) out.push(p2path[i]);
          const shorter = cleanup(out);
          const candidate = shorter.length <= out.length ? shorter : out;
          if (candidate.length < bestLen) {
            best = candidate;
            bestLen = candidate.length;
          }
          break;
        }
        if (stop) return;
      }
      return;
    }
    if (dist1(flip, twist, slice) > togo) return;
    const next = NEXT1[last];
    for (let k = 0; k < next.length; k++) {
      const m = next[k];
      path[depth] = m;
      phase1(depth + 1, togo - 1, T.flip[flip * 18 + m], T.twist[twist * 18 + m], (T.FRtoBR[slice * 24 * 18 + m] / 24) | 0, faceOf(m));
      if (stop) return;
    }
  }

  for (let d1 = 0; d1 < bestLen && !stop; d1++) {
    phase1(0, d1, flip0, twist0, slice0, 6);
    if (spent >= budget) stop = true;
  }
  if (best === null) {
    // No solution inside the bound (a valid cube is always reachable in 22 here); let the caller answer nothing.
    return { moves: null, nodes: spent };
  }
  // The cleaned solution must still solve the cube.
  const checkCube = cube.clone().apply(best);
  return { moves: checkCube.isSolved() ? best : null, nodes: spent };
}

/** The inverse of a cube state: the cube whose solution, read backwards and inverted, solves `cube`. */
export function invert(cube) {
  const out = new Cube();
  const cp = new Array(8);
  const co = new Array(8);
  const ep = new Array(12);
  const eo = new Array(12);
  for (let i = 0; i < 8; i++) cp[cube.cp[i]] = i;
  for (let i = 0; i < 8; i++) co[i] = (3 - cube.co[cp[i]]) % 3;
  for (let i = 0; i < 12; i++) ep[cube.ep[i]] = i;
  for (let i = 0; i < 12; i++) eo[i] = cube.eo[ep[i]];
  out.cp = cp;
  out.co = co;
  out.ep = ep;
  out.eo = eo;
  return out;
}

/** A solution as move numbers, read backwards with every move inverted. */
export function invertMoves(moves) {
  const out = new Array(moves.length);
  for (let i = 0; i < moves.length; i++) {
    const m = moves[moves.length - 1 - i];
    out[i] = m % 3 === 0 ? m + 2 : m % 3 === 2 ? m - 2 : m;
  }
  return out;
}

/**
 * The shorter of the best solution found for `cube` and the best found for its inverse (half the budget), with a
 * wider second pass if neither found anything. {moves, nodes}. Every budget is counted in nodes, never the clock.
 */
export function solveSet(cube, { maxLength = 22, budget = 4_500_000 } = {}) {
  const direct = solve(cube, { maxLength, budget });
  let best = direct.moves;
  let nodes = direct.nodes;
  const through = solve(invert(cube), { maxLength, budget: Math.floor(budget / 2) });
  nodes += through.nodes;
  if (through.moves !== null) {
    const inverse = invertMoves(through.moves);
    if (best === null || inverse.length < best.length) best = inverse;
  }
  if (best === null) {
    const wider = solve(cube, { maxLength: 26, budget: 4_000_000 });
    nodes += wider.nodes;
    best = wider.moves;
  }
  return { moves: best, nodes };
}
