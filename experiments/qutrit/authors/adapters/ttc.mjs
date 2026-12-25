// Run the greedy fusion decoder of ttc-simulator on a batch of syndromes.
//
//     node ttc.mjs <checkout> <problem.json> <syndromes> <corrections>
//
// Their decoder reads the charges from an error, so it gets a fixed error with the right syndrome,
// never the sampled one. What the decoder removed from it is the correction.

import fs from "node:fs";
import path from "node:path";
import { pathToFileURL } from "node:url";

const [checkout, problemPath, syndromesPath, correctionsPath] = process.argv.slice(2);
const toric = await import(pathToFileURL(path.join(checkout, "lib", "toric.ts")).href);
const { distance: L, nodes } = JSON.parse(fs.readFileSync(problemPath, "utf8"));
const syndromes = fs.readFileSync(syndromesPath);
const shots = syndromes.length / nodes;
const corrections = Buffer.alloc(shots * 2 * nodes);
let milliseconds = 0;
for (let shot = 0; shot < shots; shot++) {
  const start = errorWithSyndrome(syndromes.subarray(shot * nodes, (shot + 1) * nodes));
  const state = toric.cloneState(start);
  const before = performance.now();
  toric.decode(state);
  milliseconds += performance.now() - before;
  for (let edge = 0; edge < nodes; edge++) {
    const row = shot * 2 * nodes + edge;
    corrections[row] = (start.h[edge] - state.h[edge] + 3) % 3;
    corrections[row + nodes] = (start.v[edge] - state.v[edge] + 3) % 3;
  }
}
fs.writeFileSync(correctionsPath, corrections);
console.log(JSON.stringify({ seconds: milliseconds / 1000 }));

// Push every charge west to column 0, then north to row 0, where they cancel. Edges point east and
// south in both codes, and in ours power k adds k to the tail and -k to the head.
function errorWithSyndrome(syndrome) {
  const state = toric.emptyState(L, 3);
  const charge = Array.from(syndrome);
  for (let r = L - 1; r >= 0; r--) {
    for (let c = L - 1; c > 0; c--) {
      const west = r * L + c - 1;
      state.h[west] = (3 - charge[west + 1]) % 3;
      charge[west] = (charge[west] + charge[west + 1]) % 3;
    }
    if (r > 0) {
      state.v[(r - 1) * L] = (3 - charge[r * L]) % 3;
      charge[(r - 1) * L] = (charge[(r - 1) * L] + charge[r * L]) % 3;
    }
  }
  return state;
}
