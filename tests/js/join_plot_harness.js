// Unit harness for the report's join-plot matching (the `joinCore` script block of
// src/fusion_report_template.html), on synthetic sequence. Run: node tests/js/join_plot_harness.js
// (`cargo test` runs it when node is on PATH). Exits non-zero on the first failure.
"use strict";
const fs = require("fs");
const path = require("path");
const vm = require("vm");
const assert = require("assert");

const html = fs.readFileSync(path.join(__dirname, "..", "..", "src", "fusion_report_template.html"), "utf8");
const m = html.match(/<script id="joinCore">([\s\S]*?)<\/script>/);
assert(m, "joinCore script block not found in the template");
const sandbox = { module: { exports: {} } };
vm.runInNewContext(m[1], sandbox);
const J = sandbox.module.exports;

// Deterministic pseudo-random bases.
function gen(seed, n) {
  let x = seed >>> 0 || 1;
  let s = "";
  for (let i = 0; i < n; i++) {
    x ^= x << 13; x >>>= 0; x ^= x >>> 17; x ^= x << 5; x >>>= 0;
    s += "ACGT"[x & 3];
  }
  return s;
}
const H = 700;
const geneA = gen(11, 2000); // gene A's reference; its wall is base 1400 (1-based)
const geneB = gen(23, 2000); // gene B's reference; its wall is base 301
const left = geneA.slice(1400 - H, 1400); // A up to its wall
const right = geneB.slice(300, 300 + H); // B from its wall
const rec = {
  left: { gene: "GENEA", chrom: "chr1", strand: "+", wall: 1400, dir: 1, seq: left },
  right: { gene: "GENEB", chrom: "chr2", strand: "+", wall: 301, dir: 1, seq: right },
  order: "pair",
};
const X = left + right;
const set = J.joinWordSet(X, 11);
const tests = [];
const test = (name, fn) => tests.push([name, fn]);

test("a contig equal to the join is one forward diagonal and nothing is flagged", () => {
  const contig = left.slice(H - 300) + right.slice(0, 300);
  const V = J.joinView(contig, rec, [
    { q0: 0, q1: 300, gene: "GENEA", chrom: "chr1", r0: 1101, r1: 1400, fwd: true },
    { q0: 300, q1: 600, gene: "GENEB", chrom: "chr2", r0: 301, r1: 600, fwd: true },
  ]);
  const { F, R } = J.joinHits(V.q, V.X, 13);
  assert.strictEqual(R.length, 0, "no reverse-complement hits");
  assert.strictEqual(F.length, contig.length - 13 + 1, "every word matches once");
  for (const [i, j] of F) assert.strictEqual(j - i, H - 300, "all on one diagonal");
  for (const s of V.segs) assert.strictEqual(J.joinRelate(s, V.q, set).rel, "in join");
});

test("an inverted piece of A inside the join window is an anti-diagonal and is flagged inverted", () => {
  // A's last 300 bases with bases [100,200) of them reverse-complemented, then B.
  const a = left.slice(H - 300);
  const contig = a.slice(0, 100) + J.joinRC(a.slice(100, 200)) + a.slice(200) + right.slice(0, 300);
  const V = J.joinView(contig, rec, [
    { q0: 0, q1: 100, gene: "GENEA", fwd: true, chrom: "chr1", r0: 1101, r1: 1200 },
    { q0: 100, q1: 200, gene: "GENEA", fwd: false, chrom: "chr1", r0: 1201, r1: 1300 },
    { q0: 200, q1: 600, gene: "GENEA", fwd: true, chrom: "chr1", r0: 1301, r1: 1400 },
  ]);
  const { R } = J.joinHits(V.q, V.X, 13);
  assert(R.length >= 100 - 13 + 1 - 2, `the inverted piece matches reverse-complemented (${R.length})`);
  // Anti-diagonal: contig offset + join offset is constant along the piece.
  const sums = new Set(R.filter(([i]) => i >= 100 && i + 13 <= 200).map(([i, j]) => i + j));
  assert.strictEqual(sums.size, 1, "one anti-diagonal");
  assert.deepStrictEqual([...sums], [100 + (H - 300) + 199]);
  const rel = V.segs.map((s) => J.joinRelate(s, V.q, set).rel);
  assert.deepStrictEqual(rel, ["in join", "inverted copy of join sequence", "in join"]);
});

test("an inverted piece from between the break ends is outside the join: a flagged band", () => {
  // 120 bases of A from PAST its wall (deleted by a simple join), inverted, between A and B.
  const piece = J.joinRC(geneA.slice(1500, 1620));
  const contig = left.slice(H - 200) + piece + right.slice(0, 200);
  const V = J.joinView(contig, rec, [
    { q0: 0, q1: 200, gene: "GENEA", fwd: true, chrom: "chr1", r0: 1201, r1: 1400 },
    { q0: 200, q1: 320, gene: "GENEA", fwd: false, chrom: "chr1", r0: 1501, r1: 1620 },
    { q0: 320, q1: 520, gene: "GENEB", fwd: true, chrom: "chr2", r0: 301, r1: 500 },
  ]);
  const B = J.joinBins(V.q, V.X, 13, 1);
  // Rows of the piece (away from its edges, where words straddle into A or B) carry no hit.
  for (let r = 213; r < 307; r++) for (let c = 0; c < B.cols; c++) {
    assert.strictEqual(B.fg[r * B.cols + c] + B.rv[r * B.cols + c], 0, `row ${r} col ${c}`);
  }
  const rel = V.segs.map((s) => J.joinRelate(s, V.q, set));
  assert.deepStrictEqual(rel.map((x) => x.rel), ["in join", "not in simple join", "in join"]);
  assert.deepStrictEqual(rel.map((x) => x.ok), [true, false, true]);
});

test("a flipped record reverse-complements the contig and moves its segments", () => {
  const contig = J.joinRC(left.slice(H - 50) + right.slice(0, 50));
  const V = J.joinView(contig, Object.assign({}, rec, { flip: true }), [
    { q0: 0, q1: 50, fwd: false, gene: "GENEB" },
    { q0: 50, q1: 100, fwd: false, gene: "GENEA" },
  ]);
  assert.strictEqual(V.q, left.slice(H - 50) + right.slice(0, 50));
  assert.deepStrictEqual(V.segs.map((s) => [s.q0, s.q1, s.fwd, s.gene]), [[0, 50, true, "GENEA"], [50, 100, true, "GENEB"]]);
});

test("binning lights every base a word covers, on its own diagonal", () => {
  const contig = left.slice(H - 30) + right.slice(0, 30);
  const B = J.joinBins(contig, X, 13, 3);
  assert.strictEqual(B.cols, Math.ceil(X.length / 3));
  assert.strictEqual(B.rows, 20);
  for (let r = 0; r < B.rows; r++) {
    const c = Math.floor((H - 30 + 3 * r) / 3);
    assert(B.fg[r * B.cols + c] > 0, `diagonal bin ${r}`);
  }
});

test("join coordinates follow each window's strand, falling on a reverse-strand gene", () => {
  assert.deepStrictEqual(Array.from(J.joinCoord(rec, 0)), ["GENEA", "chr1", 701]);
  assert.deepStrictEqual(Array.from(J.joinCoord(rec, H - 1)), ["GENEA", "chr1", 1400]);
  assert.deepStrictEqual(Array.from(J.joinCoord(rec, H)), ["GENEB", "chr2", 301]);
  const minus = Object.assign({}, rec, { left: Object.assign({}, rec.left, { wall: 5000, dir: -1 }) });
  assert.deepStrictEqual(Array.from(J.joinCoord(minus, 0)), ["GENEA", "chr1", 5699]);
  assert.deepStrictEqual(Array.from(J.joinCoord(minus, H - 1)), ["GENEA", "chr1", 5000]);
});

test("strip labels are stacked top-down and never overlap", () => {
  const labs = [{ y: 50, h: 14 }, { y: 52, h: 27 }, { y: 20, h: 14 }, { y: 200, h: 14 }];
  const y = J.joinStack(labs, 10);
  const ord = [2, 0, 1, 3];
  for (let k = 1; k < ord.length; k++) {
    assert(y[ord[k]] >= y[ord[k - 1]] + labs[ord[k - 1]].h, "no overlap");
  }
  assert.strictEqual(y[3], 200, "a label with room stays at its segment");
});

test("the junction crossing reads microhomology, a clean join and an insertion", () => {
  // Each window runs through its wall, so `h` bases both genes spell appear at the end of the
  // left window and the start of the right one, but once in the contig.
  const h = 5, A = gen(41, 900), B = gen(43, 900);
  const lw = A.slice(0, H - h) + "GATCA", rw = "GATCA" + B.slice(0, H - h);
  const Xm = lw + rw;
  const hom = lw + rw.slice(h); // the contig: A, the shared bases once, then B
  const c = J.joinCross(J.joinHits(hom, Xm, 13).F, H, 13, hom.length);
  assert.strictEqual(c.l, H - 1, "left diagonal reaches x = H-1 at contig row H-1");
  assert.strictEqual(c.r, H - h, "right diagonal starts h rows lower");
  assert.strictEqual(c.shared, h);
  assert.strictEqual(c.gap, 0);
  const clean = J.joinCross(J.joinHits(X, X, 13).F, H, 13, X.length);
  assert.deepStrictEqual([clean.shared, clean.gap, clean.l, clean.r], [0, 0, H - 1, H]);
  const ins = left + "TTTTTAAG" + right;
  const g = J.joinCross(J.joinHits(ins, X, 13).F, H, 13, ins.length);
  assert.strictEqual(g.gap, 8, "an 8 bp insertion is 8 rows neither gene spells");
  assert.strictEqual(g.shared, 0);
});

test("at repetitive sequence the crossing follows each gene's own diagonal", () => {
  // The left window ends ...AGTTTTGT and the right starts TTTGTCC...: 5 shared bases, and the
  // right gene's diagonal also runs two bases into the left window (GT), lighting the junction
  // column on both diagonals.
  const A = gen(51, 900), B = gen(53, 900);
  const lw = A.slice(0, H - 12) + "CAGCAGTTTTGT", rw = "TTTGTCCTCTCC" + B.slice(0, H - 12);
  const q = lw + rw.slice(5);
  const c = J.joinCross(J.joinHits(q, lw + rw, 13).F, H, 13, q.length);
  assert.deepStrictEqual([c.l, c.r, c.shared, c.gap], [H - 1, H - 5, 5, 0]);
});

test("zoom cells are one per base inside the window, on their own diagonal", () => {
  const { F, R } = J.joinHits(X, X, 13);
  const cells = J.joinCells(F, R, 13, H - 10, H + 10, H - 10, H + 10);
  assert.strictEqual(cells.size, 20, "the forward diagonal through the window, base by base");
  for (let t = H - 10; t < H + 10; t++) assert.strictEqual(cells.get(t + "," + t), 1);
});

test("a record without windows has no view", () => {
  assert.strictEqual(J.joinView("ACGT", { why: "no wall" }, []), null);
});

// Audit 6 C6-036: the axis labels name 5'/3' by the junction's own reading; with no reading at
// all (neither the contig nor the pair) the plot claims neither. Reciprocal-type is a caption
// matter: it never moves the junction's own 5' label off the left gene.
test("the axis labels follow the junction's own 5' gene", () => {
  assert.strictEqual(typeof J.joinPrimes, "function", "joinPrimes is not exported by joinCore");
  const JC = J;
  // The contig reads its own 5' gene first (sense), whatever the pair says.
  assert.deepStrictEqual(Array.from(JC.joinPrimes({ sense: true, order: "pair", reciprocal: false })), ["5′", "3′"]);
  assert.deepStrictEqual(Array.from(JC.joinPrimes({ sense: true, order: "pair", reciprocal: true })), ["5′", "3′"],
    "a reciprocal-type contig still reads its own 5' gene on the left");
  assert.deepStrictEqual(Array.from(JC.joinPrimes({ sense: true, order: "index", reciprocal: false })), ["5′", "3′"],
    "an unordered pair's junction is labelled by its own reading");
  // Not read in sense: the pair's order put its 5' gene first.
  assert.deepStrictEqual(Array.from(JC.joinPrimes({ sense: false, order: "pair", reciprocal: false })), ["5′", "3′"]);
  // Nothing named a 5' gene: no 5'/3' claim.
  assert.deepStrictEqual(Array.from(JC.joinPrimes({ sense: false, order: "index", reciprocal: false })), [null, null]);
});

let failed = 0;
for (const [name, fn] of tests) {
  try { fn(); console.log("ok   " + name); } catch (e) { failed++; console.log("FAIL " + name + "\n     " + (e && e.message)); }
}
if (failed) { console.log(`${failed} of ${tests.length} failed`); process.exit(1); }
console.log(`all ${tests.length} passed`);
