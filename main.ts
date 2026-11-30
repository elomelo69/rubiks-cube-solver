// A two-phase solver for the 3x3x3. Reads /input/<id>/cube.txt for every instance of the set and writes a solution
// as /output/<id>/solution.txt (moves in the half-turn metric, separated by spaces).
//
// The search counts nodes, never the clock: each instance gets a fixed node budget, so two executions of the same
// set write the same bytes. The budget leaves the whole set far inside the 60 s wall on a slow machine.
import { mkdirSync, readdirSync, readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { Cube, moveName } from './cube.mjs';
import { init, solveSet } from './solver.mjs';

const I = process.env.MAKEFUN_INPUT_DIR ?? '/input';
const O = process.env.MAKEFUN_OUTPUT_DIR ?? '/output';

/** Search nodes an instance may spend: 4.5M on the cube, 2.25M on its inverse. */
const NODES = 4_500_000;

init();

for (const id of readdirSync(I).sort()) {
  const text = readFileSync(join(I, id, 'cube.txt'), 'utf8').trim();
  const cube = Cube.fromFacelets(text);
  let moves = null;
  if (cube !== null) {
    moves = solveSet(cube, { maxLength: 22, budget: NODES }).moves;
  }
  mkdirSync(join(O, id), { recursive: true });
  writeFileSync(join(O, id, 'solution.txt'), moves === null ? '\n' : moves.map(moveName).join(' ') + '\n');
}
