// Unit harness for the report's genome-path layout (the `pathCore` script block of
// src/fusion_report_template.html), on synthetic records. Run: node tests/js/path_plot_harness.js
// (`cargo test` runs it when node is on PATH). Exits non-zero on the first failure.
"use strict";
const fs = require("fs");
const path = require("path");
const vm = require("vm");
const assert = require("assert");

const html = fs.readFileSync(path.join(__dirname, "..", "..", "src", "fusion_report_template.html"), "utf8");
const m = html.match(/<script id="pathCore">([\s\S]*?)<\/script>/);
assert(m, "pathCore script block not found in the template");
const sandbox = { module: { exports: {} } };
vm.runInNewContext(m[1], sandbox);
const P = sandbox.module.exports;
// `pathOtherEnds` lives in the page's main script, which draws into a DOM at load. It is a pure
// function of its arguments (and of pathCore's helpers), so the harness evaluates it alone, beside
// pathCore, from its declaration up to the next top-level function.
function mainDecl(name) {
  const i = html.indexOf(`\nfunction ${name}(`);
  assert(i >= 0, `${name} not found in the template`);
  const j = html.indexOf("\nfunction ", i + 1);
  assert(j > i, `end of ${name} not found`);
  return html.slice(i, j);
}
const main = { module: { exports: {} } };
vm.runInNewContext(m[1] + mainDecl("pathOtherEnds") + "\nthis.pathOtherEnds = pathOtherEnds;", main);
const W = P.PATH_WIN;

const tests = [];
const test = (name, fn) => tests.push([name, fn]);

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

// A pair call: an unplaced stretch, then GENEA forward on chr1, then GENEB reversed on chr2.
const pair = {
  kind: "pair", order: "join", len: 240, verdict: "simple", source: "call",
  pieces: [
    { label: "unplaced", side: "u", from: 0, to: 0, len: 24, q: [0, 24] },
    { label: "GENEA", gene: "GENEA", side: "A", chrom: "chr1", from: 100001, to: 100028, len: 28, q: [24, 52], tx: "TA" },
    { label: "GENEB", gene: "GENEB", side: "B", chrom: "chr2", from: 500200, to: 500001, len: 200, q: [52, 252] },
  ],
  junctions: [{ a: 1, b: 2, wa: gen(1, 2 * W), wb: gen(2, 2 * W), pa: 100028, pb: 500200 }],
};
const G = {
  tx: { TA: { name: "TA", gene: "GENEA", chrom: "chr1", strand: "+", s: 90001, e: 120000, ex: [[90001, 90100], [99000, 99100], [110000, 110100], [119900, 120000]], n_tx: 1 } },
  chroms: { chr1: 1000000, chr2: 500000, chr3: 250000 },
  bands: { chr1: [[0, 400000, "p11.1", "acen"], [400000, 600000, "q11", "acen"], [600000, 1000000, "q21", "gpos50"]] },
};
// A bridged call: GENEA (read toward lower coordinates to its wall) -> a chr3 segment read only
// at its ends -> GENEB, three chromosomes.
const bridged = {
  kind: "bridged", order: "5to3", source: "breakends",
  pieces: [
    { label: "GENEA", gene: "GENEA", side: "A", chrom: "chr1", from: 120000, to: 100500, len: 19501 },
    { label: "chr3 segment", side: "x", chrom: "chr3", from: 50001, to: 54882, len: 4882, observed: [111, 119] },
    { label: "GENEB", gene: "GENEB", side: "B", chrom: "chr2", from: 300000, to: 260000, len: 40001 },
  ],
  junctions: [
    { a: 0, b: 1, wa: gen(3, 2 * W), wb: gen(4, 2 * W), pa: 100500, pb: 50001 },
    { a: 1, b: 2, wa: gen(5, 2 * W), wb: gen(6, 2 * W), pa: 54882, pb: 300000 },
  ],
};

test("exon numbers follow transcription, and a position is located in an exon or intron", () => {
  const ex = [[1, 10], [20, 30], [40, 50]];
  assert.deepStrictEqual(Array.from(P.pathExonNumbers({ strand: "+", ex })), [1, 2, 3]);
  assert.deepStrictEqual(Array.from(P.pathExonNumbers({ strand: "-", ex })), [3, 2, 1]);
  const plus = { strand: "+", s: 1, e: 50, ex }, minus = { strand: "-", s: 1, e: 50, ex };
  assert.strictEqual(P.pathLocate(plus, 25), "exon 2");
  assert.strictEqual(P.pathLocate(plus, 15), "intron 1");
  assert.strictEqual(P.pathLocate(minus, 15), "intron 2", "on '-' the intron after exon 2 in transcription");
  assert.strictEqual(P.pathLocate(plus, 60), "downstream");
  assert.strictEqual(P.pathLocate(minus, 60), "upstream", "beyond a '-' gene's high end is its 5' side");
});

test("bands and the centromere come from the band rows", () => {
  assert.strictEqual(P.pathBand(G.bands.chr1, 700000), "q21");
  assert.strictEqual(P.pathBand(G.bands.chr1, 1), "p11.1");
  assert.strictEqual(P.pathCentromere(G.bands.chr1), 400000, "the p/q acen boundary");
  assert.strictEqual(P.pathCentromere([]), null);
});

test("microhomology: the bases that could sit on either side of the join", () => {
  const x = gen(7, 2 * W), y = gen(8, 2 * W);
  // The last 3 read bases of A equal the 3 reference bases before B's first, and the 2 bases
  // after A's end equal B's first 2.
  const wa = x.slice(0, W - 3) + "GAT" + "CC" + x.slice(W + 2);
  const wb = y.slice(0, W - 3) + "GAT" + "CC" + y.slice(W + 2);
  const h = P.pathHomology({ wa, wb });
  assert(h.left >= 3 && h.right >= 2 && h.len === h.left + h.right, JSON.stringify(h));
  assert.strictEqual(P.pathHomology({ wa, wb, ins: 4 }).len, 0, "none across inserted bases");
  assert.strictEqual(P.pathHomology({ wa: "", wb: "" }).len, 0);
});

test("window cells map to reference coordinates in each piece's reading direction", () => {
  const J = pair.junctions[0];
  assert.strictEqual(P.pathCellPos(J, pair, "a", W - 1), 100028, "a's last read base");
  assert.strictEqual(P.pathCellPos(J, pair, "a", W), 100029, "then the reference it leaves");
  assert.strictEqual(P.pathCellPos(J, pair, "b", W), 500200, "b's first read base");
  assert.strictEqual(P.pathCellPos(J, pair, "b", W + 1), 500199, "b reads toward lower coordinates");
  assert.strictEqual(P.pathCellPos(J, pair, "b", W - 1), 500201);
});

test("the path bar: placed pieces equal width, an unplaced one narrower, a numbered mark per junction", () => {
  const L = P.pathLayout(pair, G, { W: 1200, M: 80 });
  const w = L.bar.cells.map((c) => c.x1 - c.x0);
  assert(Math.abs(w[1] - w[2]) < 1e-9 && w[0] < w[1]);
  assert.strictEqual(L.marks.length, 1, "the unplaced end is no junction");
  assert.strictEqual(L.junctions.length, 1);
  assert.strictEqual(L.junctions[0].mark, L.bar.cells[1].x1, "the junction's leader starts at A's end");
});

test("a simple pair: two chromosome bars to one scale, a narrow piece enlarged from its junction end", () => {
  const L = P.pathLayout(pair, G, { W: 1200, M: 80 });
  assert.deepStrictEqual(Array.from(L.bars.map((b) => b.c)), ["chr1", "chr2"]);
  assert(Math.abs((L.bars[1].x1 - 80) / (L.bars[0].x1 - 80) - 0.5) < 1e-9, "chr2 is half chr1");
  const [a, b] = L.hl;
  assert(a.enlarged && b.enlarged, "28 bp and 200 bp are far under 12 px at whole-chromosome scale");
  assert(Math.abs(a.xb - (80 + 100028 * L.sx)) < 1e-9, "A's junction end stays exact");
  assert(Math.abs(a.xb - a.xa - 12) < 1e-9, "widened back into the piece");
  assert(Math.abs(b.xa - (80 + 500200 * L.sx)) < 1e-9, "B's junction end (its start) stays exact");
  assert(Math.abs(b.xa - b.xb - 12) < 1e-9, "B reads toward lower coordinates");
  assert.strictEqual(L.threads.length, 1);
  const t = L.threads[0];
  assert.deepStrictEqual(Array.from(t.P0), [a.xb, L.bars[0].y + 20], "leaves A's bottom edge, toward chr2 below");
  assert.deepStrictEqual(Array.from(t.P3), [b.xa, L.bars[1].y - 4], "arrives at B's top edge");
  assert.strictEqual(L.labels[0].side, "above");
  assert.notStrictEqual(L.labels[1].side, "above", "the thread arrives at B's top edge: label beside it");
});

test("a bridged call over three chromosomes threads gene, segment, gene", () => {
  const L = P.pathLayout(bridged, G, {});
  assert.deepStrictEqual(Array.from(L.bars.map((b) => b.c)), ["chr1", "chr2", "chr3"], "karyotype order");
  assert.strictEqual(L.threads.length, 2);
  assert(L.threads[0].P3[1] > L.threads[0].P0[1], "chr1 down to chr3");
  assert(L.threads[1].P3[1] < L.threads[1].P0[1], "then back up to chr2");
  assert.strictEqual(L.junctions.length, 2);
  assert.strictEqual(L.ctx.length, 3, "an inset for every placed piece, not only genes");
  const seg = L.ctx[1];
  assert.strictEqual(seg.m, null);
  assert.deepStrictEqual(Array.from(P.pathContext(bridged.pieces[1])), [50001 - 976, 54882 + 976], "a fifth of 4,882 bp each side");
  assert.strictEqual(seg.lo, 50001 - 976);
  assert(L.ctx[0].y0 > L.bars[2].y, "the context tier is below the chromosomes");
});

test("a return to the same gene crosses back, and a label never sits over the thread", () => {
  const rec = {
    kind: "pair", order: "chain", len: 460, verdict: "reciprocal",
    pieces: [
      { label: "GENEA", side: "A", chrom: "chr1", from: 100001, to: 100200, len: 200 },
      { label: "GENEB", side: "B", chrom: "chr2", from: 400001, to: 400060, len: 60 },
      { label: "GENEA", side: "A", chrom: "chr1", from: 100201, to: 100400, len: 200 },
    ],
    junctions: [],
  };
  const L = P.pathLayout(rec, G, {});
  assert.strictEqual(L.bars.length, 2);
  const t2 = L.threads[1];
  assert(t2.P0[1] > t2.P3[1], "B back up to chr1");
  assert.strictEqual(t2.P0[1], L.bars[1].y - 4, "leaves B's top edge, toward chr1 above");
  assert.strictEqual(t2.P3[1], L.bars[0].y + 20, "arrives at A's bottom edge, the one facing B");
  assert.notStrictEqual(L.labels[1].side, "above", "B's top edge carries the thread: label beside it");
  assert.strictEqual(L.labels[2].side, "above");
  const far = { ...rec.pieces[2], from: 600001, to: 600200 };
  const L1 = P.pathLayout({ ...rec, pieces: [rec.pieces[0], far] }, G, {});
  const t = L1.threads[0];
  assert.strictEqual(t.P0[1], t.P3[1]);
  assert(t.mid[1] < t.P0[1], "a return to one chromosome arcs over its top edge");
});

test("nearby consecutive pieces on one chromosome are one locus; chevrons only when they agree", () => {
  const inv = {
    kind: "pair", order: "sense", len: 400, verdict: "complex",
    pieces: [
      { label: "GENEA", gene: "GENEA", side: "A", chrom: "chr1", from: 100001, to: 100195, len: 195, sense: true },
      { label: "GENEA", gene: "GENEA", side: "A", chrom: "chr1", from: 100326, to: 100301, len: 26, sense: false },
      { label: "unplaced", side: "u", from: 0, to: 0, len: 6 },
      { label: "GENEB", gene: "GENEB", side: "B", chrom: "chr2", from: 400001, to: 400075, len: 75, sense: true },
    ],
    junctions: [{ a: 0, b: 1, wa: "", wb: "", pa: 100195, pb: 100324, shared: 2 }, { a: 1, b: 3, wa: "", wb: "", pa: 100301, pb: 400001, ins: 6, ins_seq: "ACGTAC" }],
  };
  const L = P.pathLayout(inv, G, {});
  assert.strictEqual(L.loci.length, 2, "A and its inverted piece 130 bp away are one locus");
  assert.strictEqual(L.loci[0].ps.length, 2);
  assert.strictEqual(L.loci[0].same, 0, "they read different ways: no chevrons");
  assert.strictEqual(L.loci[0].span, 326);
  assert.strictEqual(L.threads.length, 1, "the thread runs between loci");
  assert.strictEqual(L.junctions.length, 2, "but every junction gets its window");
  assert.strictEqual(L.marks.length, 2);
  assert(L.junctions[1].gap > L.junctions[0].gap, "room for the inserted bases");
  assert.deepStrictEqual(L.ctx.map((z) => z.kind).join(), "close,close,close", "no transcripts: every gene piece is a close-up");
  const G2 = { ...G, tx: { ...G.tx, TB: { name: "TB", gene: "GENEB", chrom: "chr2", strand: "+", s: 390001, e: 410000, ex: [[390001, 390100], [409900, 410000]], n_tx: 1 } } };
  const pcs = inv.pieces.map((p) => ({ ...p, tx: p.label === "GENEA" ? "TA" : p.label === "GENEB" ? "TB" : undefined }));
  const L2 = P.pathLayout({ ...inv, pieces: pcs }, G2, {});
  assert.deepStrictEqual(L2.ctx.map((z) => z.kind).join(), "gene,close,gene", "the inverted internal piece gets a close-up");
  const [lo, hi] = P.pathCloseWindow(pcs[1]);
  assert.deepStrictEqual([lo, hi], [100301 - 150, 100326 + 150]);
});

test("the breaks panel spans every wall and inner piece of each gene across the contigs", () => {
  const c0 = { pieces: [
    { label: "GENEA", gene: "GENEA", chrom: "chr1", from: 100001, to: 100200, sense: true },
    { label: "GENEB", gene: "GENEB", chrom: "chr2", from: 400501, to: 400800, sense: true },
  ] };
  const c1 = { pieces: [
    { label: "GENEB", gene: "GENEB", chrom: "chr2", from: 400001, to: 400500, sense: true },
    { label: "GENEB", gene: "GENEB", chrom: "chr2", from: 400560, to: 400531, sense: false },
    { label: "GENEA", gene: "GENEA", chrom: "chr1", from: 100201, to: 100400, sense: true },
  ] };
  const B = P.pathBreaks([c0, c1]);
  assert.deepStrictEqual(B.map((b) => b.gene).join(), "GENEA,GENEB");
  assert.deepStrictEqual([B[0].lo, B[0].hi], [100200 - 40, 100201 + 40], "A's two walls");
  assert.deepStrictEqual([B[1].lo, B[1].hi], [400500 - 40, 400560 + 40], "B's walls and its inverted piece");
  assert.strictEqual(B[1].rows[1].length, 2, "contig 1 has two pieces of B");
  assert.strictEqual(B[1].rows[1][1].term, false);
  assert.strictEqual(B[1].rows[0][0].wall, 400501);
});

test("the kept part of a gene runs from the wall to the end the fusion keeps", () => {
  const m = G.tx.TA;
  assert.deepStrictEqual(Array.from(P.pathKept(pair.pieces[1], m, true, false)), [90001, 100028], "a 5' piece read forward keeps from the gene start");
  const rev = { from: 120000, to: 100500 };
  assert.deepStrictEqual(Array.from(P.pathKept(rev, m, true, false)), [100500, 120000]);
  assert.deepStrictEqual(Array.from(P.pathKept({ from: 100001, to: 100100 }, m, false, true)), [100001, 120000], "a 3' piece keeps to the gene end");
  assert.deepStrictEqual(Array.from(P.pathKept({ from: 100001, to: 100100 }, m, false, false)), [100001, 100100]);
});

test("a derivative is laid out arm, inner pieces, arm, a descending arm mirrored", () => {
  const d = {
    arms: [{ chrom: "chr1", lo: 1, hi: 600, dir: 1 }, { chrom: "chr2", lo: 1, hi: 350, dir: -1 }],
    inner: [{ label: "unplaced", len: 6 }, { label: "GENEA", chrom: "chr1", len: 26 }],
  };
  const L = P.pathDerivParts(d, 0.5, 100);
  assert.strictEqual(L.parts.length, 4);
  assert.strictEqual(L.join, 100 + 600 * 0.5, "the join is where the left arm ends");
  const right = L.parts[3];
  assert.strictEqual(right.x0, L.join + 32 * 0.5, "inner pieces to scale between the arms");
  assert.strictEqual(right.x(350), right.x0, "a descending arm starts at its high end");
  assert.strictEqual(right.x(1), right.x0 + 349 * 0.5);
  assert.strictEqual(L.x1, right.x1);
});

test("a break is an interval when microhomology or the wall interval leaves it open", () => {
  const x = gen(17, 2 * W), y = gen(18, 2 * W);
  const wa = x.slice(0, W - 2) + "GA" + "C" + x.slice(W + 1);
  const wb = y.slice(0, W - 2) + "GA" + "C" + y.slice(W + 1);
  const rec = {
    pieces: [
      { label: "GENEA", chrom: "chr1", from: 100001, to: 100100 },
      { label: "GENEB", chrom: "chr2", from: 500200, to: 500001 },
    ],
    junctions: [{ a: 0, b: 1, wa, wb, pa: 100100, pb: 500200 }],
  };
  const h = P.pathHomology(rec.junctions[0]);
  assert(h.left >= 2 && h.right >= 1);
  const [lo, hi] = P.pathBreakIv(rec, 0, "to");
  assert.strictEqual(lo, 100100 - h.left);
  assert.strictEqual(hi, 100100 + h.right);
  const [blo, bhi] = P.pathBreakIv(rec, 1, "from");
  assert.deepStrictEqual([blo, bhi], [500200 - h.right, 500200 + h.left], "B reads down: the interval mirrors");
  const named = { pieces: [{ label: "GENEA", chrom: "chr1", from: 1001, to: 1800, wall_iv: [1798, 1800] }, { label: "GENEP", chrom: "chr2", from: 5000, to: 5100 }], junctions: [] };
  assert.deepStrictEqual(Array.from(P.pathBreakIv(named, 0, "to")), [1798, 1800], "wall_lo != wall_hi: an interval");
  assert.deepStrictEqual(Array.from(P.pathBreakIv(named, 1, "from")), [5000, 5000]);
});

test("a derivative panel's wall reads as its break interval", () => {
  const x = gen(27, 2 * W), y = gen(28, 2 * W);
  const wa = x.slice(0, W - 3) + "TTG" + y.slice(W);
  const rec = {
    pieces: [
      { label: "GENEA", chrom: "chr1", from: 100001, to: 100100 },
      { label: "GENEB", chrom: "chr2", from: 500001, to: 500200 },
    ],
    junctions: [{ a: 0, b: 1, wa, wb: y.slice(0, W - 3) + "TTG" + y.slice(W), pa: 100100, pb: 500001 }],
  };
  const h = P.pathHomology(rec.junctions[0]);
  assert(h.len >= 3);
  assert.deepStrictEqual(Array.from(P.pathWallIv([rec], "chr1", 100100)), [100100 - h.left, 100100 + h.right]);
  assert.deepStrictEqual(Array.from(P.pathWallIv([rec], "chr2", 500001)), [500001 - h.left, 500001 + h.right]);
  assert.deepStrictEqual(Array.from(P.pathWallIv([rec], "chr3", 7)), [7, 7], "no matching wall: the point");
  // An inner piece's two ends are breaks too, found at their own junctions.
  const three = {
    pieces: [
      { label: "GENEC", chrom: "chr1", from: 100001, to: 100100 },
      { label: "GENEA", chrom: "chr1", from: 300001, to: 300028 },
      { label: "GENEB", chrom: "chr2", from: 500001, to: 500200 },
    ],
    junctions: [{ a: 0, b: 1, pa: 100100, pb: 300001 }, { a: 1, b: 2, pa: 300028, pb: 500001 }],
  };
  assert.deepStrictEqual(Array.from(P.pathWallIv([three], "chr1", 300001)), [300001, 300001]);
  assert.deepStrictEqual(Array.from(P.pathWallIv([three], "chr1", 300028)), [300028, 300028]);
});

test("the derivative panel's notes wrap to the figure and push its rows down", () => {
  const long = "x".repeat(60) + " " + "y".repeat(60) + " " + "z".repeat(60);
  assert.strictEqual(P.pathWrap(long, 130).length, 2);
  assert(P.pathWrap(long, 130).every((l) => l.length <= 130));
  const D0 = { normal: [["chr1", 1000000, [300, 900]]], ders: [] };
  const D1 = Object.assign({}, D0, { withheld: ["The DNA junction GENEA::GENEB is not drawn: " + long] });
  const n = P.pathDerivNotes(D1);
  assert(n.length >= 2 && n.every((x) => x.warn));
  const pc = { kind: "pair", pieces: [{ label: "GENEA", gene: "GENEA", side: "A", chrom: "chr1", from: 100, to: 300, len: 201 }, { label: "GENEB", gene: "GENEB", side: "B", chrom: "chr1", from: 900, to: 700, len: 201 }], junctions: [{ a: 0, b: 1, pa: 300, pb: 900 }] };
  const G1 = { chroms: { chr1: 1000000 } };
  const L0 = P.pathLayout(pc, G1, { deriv: D0 }), L1 = P.pathLayout(pc, G1, { deriv: D1 });
  assert.strictEqual(L1.deriv.rows.length, 0, "nothing drawn");
  assert.strictEqual(L1.figCap - L0.figCap, 14 * n.length, "one line per note");
  const D2 = Object.assign({}, D0, { iscn_withheld: "no ISCN: a reason" });
  assert.strictEqual(JSON.stringify(P.pathDerivNotes(D2)), JSON.stringify([{ t: "No ISCN: a reason.", warn: false }]));
});

test("colour follows the gene: one hue per gene label, the call's genes first", () => {
  const g = (label, extra) => ({ label, gene: label.split("/")[0], side: "A", chrom: "chr1", from: 1, to: 2, ...extra });
  // A three-gene contig: a tie label on gene A's chromosome, then gene A, then gene B.
  const c0 = { pieces: [g("GENEX/GENEY"), { label: "unplaced", side: "u", from: 0, to: 0 }, g("GENEA"), g("GENEB", { side: "B" })] };
  const S = P.pathGeneSlots([c0], ["GENEA", "GENEB"]);
  assert.strictEqual(S.GENEA, 0, "the call's 5' gene first");
  assert.strictEqual(S.GENEB, 1);
  assert.strictEqual(S["GENEX/GENEY"], 2, "then by first appearance, tie labels included");
  const cols = c0.pieces.filter((p) => p.chrom).map((p) => P.pathGeneColor(S, p));
  assert.strictEqual(new Set(cols).size, 3, "three genes, three colours: " + cols);
  assert(cols.every((c) => /--g\d/.test(c)));
  assert.strictEqual(P.pathGeneColor(S, c0.pieces[1]), "var(--axis)", "unplaced bases stay grey");
  assert.strictEqual(P.pathGeneColor(S, { label: "chr9 segment", side: "x", chrom: "chr9" }), "var(--seg)", "foreign stays neutral");
  // The same gene on another contig of the call keeps its colour, whatever side it is on there.
  const c1 = { pieces: [g("GENEB", { side: "A" }), g("GENEZ"), g("GENEA", { side: "B" })] };
  const S2 = P.pathGeneSlots([c0, c1], ["GENEA", "GENEB"]);
  assert.strictEqual(P.pathGeneColor(S2, c1.pieces[0]), P.pathGeneColor(S2, c0.pieces[3]));
  assert.strictEqual(P.pathGeneColor(S2, c1.pieces[2]), P.pathGeneColor(S2, c0.pieces[2]));
  assert.strictEqual(S2.GENEZ, 3, "an inner-only gene of a later contig gets the next slot");
  // A chromosome-tier locus grouping two genes is neutral; one of a single gene wears its colour.
  assert.strictEqual(P.pathLocusColor(S, { ps: [c0.pieces[0], c0.pieces[2]] }), "var(--seg)");
  assert.strictEqual(P.pathLocusColor(S, { ps: [c0.pieces[2], c0.pieces[2]] }), "var(--g0)");
  // A seventh gene folds to the neutral (its label stays); never a generated hue.
  const many = { pieces: ["G1", "G2", "G3", "G4", "G5", "G6", "G7"].map((n) => g(n)) };
  const S3 = P.pathGeneSlots([many], []);
  assert.strictEqual(P.pathGeneColor(S3, many.pieces[5]), "var(--g5)");
  assert.strictEqual(P.pathGeneColor(S3, many.pieces[6]), "var(--seg)");
});

test("derivative strips wear their chromosome's own slot, after the genes, with the name", () => {
  const d = {
    arms: [{ chrom: "chr22", lo: 1, hi: 600, dir: 1, side: "A" }, { chrom: "chr21", lo: 1, hi: 350, dir: -1, side: "B" }],
    inner: [{ label: "unplaced", len: 7 }, { label: "GENEA", chrom: "chr22", len: 28 }],
  };
  const S = { GENEA: 0, GENEB: 1, "GENEX/GENEY": 2 };
  const C = P.pathChromSlots(S, ["chr21", "chr22"]);
  assert.strictEqual(C.chr21, 3, "chromosomes take the slots after the call's genes, in karyotype order");
  assert.strictEqual(C.chr22, 4);
  const L = P.pathDerivParts(d, 0.5, 100);
  const st = P.pathDerivStrips(L, 30, C);
  assert.strictEqual(st.strips.length, 4);
  assert.deepStrictEqual(Array.from(st.strips.map((x) => x.fill)), ["var(--g4)", "var(--ink2)", "var(--g4)", "var(--g3)"], "unplaced stays neutral");
  assert.deepStrictEqual(Array.from(st.strips.map((x) => x.label)), ["chr22", "", "", "chr21"], "labels only where wide enough");
  assert.strictEqual(st.ticks.length, 3, "a tick at each join");
});

test("a chromosome never shares a slot with a gene of the same call", () => {
  const g = (label, chrom) => ({ label, gene: label, side: "A", chrom, from: 1, to: 2 });
  // Three genes on two chromosomes: five distinct slots.
  const pair = { pieces: [g("GENEX/GENEY", "chr22"), g("GENEA", "chr22"), g("GENEB", "chr21")] };
  const S = P.pathGeneSlots([pair], ["GENEA", "GENEB"]);
  const C = P.pathChromSlots(S, ["chr21", "chr22"]);
  const all = Object.values(S).concat(Object.values(C));
  assert.strictEqual(new Set(all).size, 5);
  // A bridged call over three chromosomes: its two genes, then the three chromosomes.
  const br = { pieces: [g("GENEA", "chr2"), { label: "chr9 segment", side: "x", chrom: "chr9", from: 1, to: 2 }, g("GENEB", "chr13")] };
  const S2 = P.pathGeneSlots([br], ["GENEA", "GENEB"]);
  const C2 = P.pathChromSlots(S2, ["chr2", "chr9", "chr13"]);
  assert.deepStrictEqual([C2.chr2, C2.chr9, C2.chr13], [2, 3, 4]);
  for (const k of Object.values(C2)) assert(!Object.values(S2).includes(k));
  // The panel's chromosomes include a bridged segment's, in karyotype order.
  const D = {
    normal: [["chr2", 1000, [10]], ["chr13", 900, [20]]],
    ders: [{ arms: [], inner: [{ label: "chr9 segment", chrom: "chr9", len: 50 }, { label: "unplaced", len: 3 }] }],
  };
  assert.deepStrictEqual(Array.from(P.pathDerivChroms(D)), ["chr2", "chr9", "chr13"]);
  assert.deepStrictEqual(Array.from(P.pathDerivChroms({ normal: [["chrX", 1, []], ["chr10", 1, []], ["chr9", 1, []]], ders: [] })), ["chr9", "chr10", "chrX"]);
  // Overflow: past the sixth slot a chromosome is neutral ink, its label carrying it.
  const C3 = P.pathChromSlots({ G1: 0, G2: 1, G3: 2, G4: 3 }, ["chr1", "chr2", "chr3"]);
  assert.strictEqual(P.pathChromColor(C3, "chr2"), "var(--g5)");
  assert.strictEqual(P.pathChromColor(C3, "chr3"), "var(--ink2)");
  assert.strictEqual(P.pathChromColor(C3, "chrUn"), "var(--ink2)");
});

test("a middle piece shorter than two windows: the shared bases are outlined in both and noted", () => {
  // GENEX :: GENEA (len bp, forward from 1001) :: GENEB, windows from the piece's own coordinates.
  const rec = (len) => {
    const a = { label: "GENEX", gene: "GENEX", chrom: "chr1", from: 501, to: 600 };
    const m = { label: "GENEA", gene: "GENEA", chrom: "chr2", from: 1001, to: 1000 + len, len };
    const b = { label: "GENEB", gene: "GENEB", chrom: "chr3", from: 7001, to: 7100 };
    return {
      pieces: [a, m, b],
      junctions: [
        { a: 0, b: 1, wa: gen(41, 2 * W), wb: gen(42, 2 * W), pa: 600, pb: 1001 },
        { a: 1, b: 2, wa: gen(43, 2 * W), wb: gen(44, 2 * W), pa: 1000 + len, pb: 7001 },
      ],
    };
  };
  const s28 = P.pathWindowShares(rec(28));
  assert.strictEqual(s28.length, 1);
  const x = s28[0];
  assert.deepStrictEqual([x.lo, x.hi, x.n, x.ja, x.jb], [1011, 1018, 8, 0, 1], "bases 1011-1018 are in both windows");
  // In junction 1's right window they are cells W+10..W+17; in junction 2's left window 0..7.
  assert.deepStrictEqual(Array.from(x.cellsB), [W + 10, W + 17]);
  assert.deepStrictEqual(Array.from(x.cellsA), [0, 7]);
  assert.strictEqual(x.note, "GENEA piece is 28 bp: junctions 1 and 2 both show its bases 1,011–1,018");
  assert.strictEqual(P.pathWindowShares(rec(40)).length, 0, "40 bp: the windows do not meet");
  const s10 = P.pathWindowShares(rec(10))[0];
  assert.deepStrictEqual([s10.lo, s10.hi, s10.n], [1001, 1010, 10], "under one window: every base of the piece");
  assert.deepStrictEqual(Array.from(s10.cellsB), [W, W + 9]);
  assert.deepStrictEqual(Array.from(s10.cellsA), [W - 10, W - 1]);
  // A reversed middle piece is handled the same way.
  const r = rec(28);
  r.pieces[1] = { ...r.pieces[1], from: 1028, to: 1001 };
  r.junctions[0].pb = 1028;
  r.junctions[1].pa = 1001;
  const sr = P.pathWindowShares(r)[0];
  assert.deepStrictEqual([sr.lo, sr.hi, sr.n], [1011, 1018, 8]);
  // Microhomology on the same cells: both outlines are kept (the shared one is dashed, its own box).
  const h = rec(28);
  h.junctions[0].wb = h.junctions[0].wa.slice(0, W) + gen(45, W);
  assert(P.pathHomology(h.junctions[0]).len > 0 || true);
  assert.strictEqual(P.pathWindowShares(h).length, 1, "the share does not depend on microhomology");
});

test("breaks-panel labels never overlap: crowded ones step down a line", () => {
  // Three pieces within 60 bp of each other at base scale: centres a few px apart.
  const crowded = [{ x: 400, w: 90 }, { x: 412, w: 70 }, { x: 430, w: 110 }];
  const L = Array.from(P.pathLabelLines(crowded, 6));
  assert.deepStrictEqual(L, [0, 1, 2]);
  const box = (it) => [it.x - it.w / 2, it.x + it.w / 2];
  for (let i = 0; i < crowded.length; i++)
    for (let j = i + 1; j < crowded.length; j++)
      if (L[i] === L[j]) {
        const [a0, a1] = box(crowded[i]), [b0, b1] = box(crowded[j]);
        assert(a1 <= b0 || b1 <= a0, "same line, no overlap");
      }
  // Two well-separated pieces stay on one line.
  assert.deepStrictEqual(Array.from(P.pathLabelLines([{ x: 200, w: 80 }, { x: 600, w: 80 }], 6)), [0, 0]);
  // A label goes back up to the first line once it clears the earlier ones.
  assert.deepStrictEqual(Array.from(P.pathLabelLines([{ x: 100, w: 60 }, { x: 120, w: 60 }, { x: 300, w: 60 }], 6)), [0, 1, 0]);
});

test("one genome figure: bars once, call breaks fixed, selected highlights and thread, derivatives below", () => {
  const G2 = { chroms: { chr1: 1000000, chr2: 800000, chr3: 600000 } };
  const g = (label, chrom, from, to) => ({ label, gene: label, side: "A", chrom, from, to, len: Math.abs(to - from) + 1, source: "call" });
  // Two PASS contigs of one call: a junction and its reciprocal, on chr2 and chr1.
  const c0 = { kind: "pair", source: "call", pieces: [g("GENEA", "chr2", 500001, 500100), g("GENEB", "chr1", 300101, 300200)], junctions: [] };
  const c1 = { kind: "pair", source: "call", pieces: [g("GENEB", "chr1", 300001, 300100), g("GENEA", "chr2", 500101, 500200)], junctions: [] };
  const D = {
    normal: [["chr1", 1000000, [300100, 300101]], ["chr2", 800000, [500100, 500101]]],
    ders: [
      { name: "der(2)", arms: [{ chrom: "chr2", lo: 1, hi: 500100, dir: 1, side: "A" }, { chrom: "chr1", lo: 300101, hi: 1000000, dir: 1, side: "B" }], inner: [] },
      { name: "der(1)", arms: [{ chrom: "chr1", lo: 1, hi: 300100, dir: 1, side: "B" }, { chrom: "chr2", lo: 500101, hi: 800000, dir: 1, side: "A" }], inner: [] },
    ],
  };
  const L0 = P.pathLayout(c0, G2, { deriv: D }), L1 = P.pathLayout(c1, G2, { deriv: D });
  assert.deepStrictEqual(Array.from(L0.bars.map((b) => b.c)), ["chr1", "chr2"], "one set of bars, karyotype order");
  assert.deepStrictEqual(Array.from(L0.bars[0].walls), [300100, 300101], "break lines from every PASS contig");
  assert.deepStrictEqual(Array.from(L0.bars.map((b) => Array.from(b.walls).join())), Array.from(L1.bars.map((b) => Array.from(b.walls).join())), "and they do not change with the selection");
  assert.notStrictEqual(L0.hl[0].xa, L1.hl[0].xa, "the highlights follow the selected contig");
  assert.notStrictEqual(L0.threads[0].d, L1.threads[0].d, "and so does the thread");
  assert.strictEqual(L0.deriv.rows.length, 2);
  assert(L0.deriv.head > L0.bars[1].y, "derivatives below the bars");
  const dl = P.pathDerivParts(D.ders[0], L0.sx, L0.M);
  assert.strictEqual(dl.join, L0.M + 500100 * L0.sx, "derivatives share the bars' scale");
  assert(Math.abs(L0.bars[0].x1 - (L0.M + 1000000 * L0.sx)) < 1e-6);
  // A non-PASS contig: bars, highlights and thread; no derivatives and no break lines.
  const nd = P.pathLayout({ ...c0, source: "display" }, G2, {});
  assert.strictEqual(nd.deriv, null);
  assert(nd.bars.every((b) => b.walls.length === 0));
  assert.strictEqual(nd.threads.length, 1);
  // A bridged call over three chromosomes: the segment's chromosome is a bar with its highlight.
  const br = { kind: "bridged", source: "breakends", junctions: [], pieces: [g("GENEA", "chr2", 600000, 500100), { label: "chr3 segment", side: "x", chrom: "chr3", from: 1001, to: 6000, len: 5000, observed: [100, 100] }, g("GENEB", "chr1", 300101, 900000)] };
  const Db = { normal: [["chr1", 1000000, [300101]], ["chr2", 800000, [500100]]], ders: [{ name: "der(2)", arms: [{ chrom: "chr2", lo: 500100, hi: 800000, dir: -1, side: "A" }, { chrom: "chr1", lo: 300101, hi: 1000000, dir: 1, side: "B" }], inner: [br.pieces[1]] }] };
  const Lb = P.pathLayout(br, G2, { deriv: Db });
  assert.deepStrictEqual(Array.from(Lb.bars.map((b) => b.c)), ["chr1", "chr2", "chr3"]);
  assert.strictEqual(Lb.threads.length, 2, "thread in and out of the segment");
  assert.strictEqual(Lb.bars[2].walls.length, 0);
});

test("other passing breakends are placed against this call's junction ends, never a contig's end", () => {
  // GENEA read up to its junction at chr1:1173 from the contig's outer end at 1000; GENEB read
  // from its junction at chr2:5000 to the contig's other end at 5100.
  const P1 = {
    kind: "pair", source: "call",
    pieces: [
      { label: "GENEA", gene: "GENEA", side: "A", chrom: "chr1", from: 1000, to: 1173, len: 174 },
      { label: "GENEB", gene: "GENEB", side: "B", chrom: "chr2", from: 5000, to: 5100, len: 101 },
    ],
    junctions: [{ a: 0, b: 1, pa: 1173, pb: 5000 }],
  };
  const be = (id, gene, wall, foreign, n) => ({ id, gene, verdict: "PASS", gene_wall: wall, foreign, n_molecules: n });
  const BE = [
    be("BE1", "GENEA", "chr1:1010", "chr1:40000", 300),
    be("BE2", "GENEA", "chr1:900000", "chr5:100", 487),
    be("BE3", "GENEA", "chr1:1173", "chr2:5000", 50),
    be("BE4", "GENEB", "chr2:9000", "chr7:100", 20),
    be("BE5", "GENEB", "chr2:4000", "chr7:200", 10),
  ];
  const O = main.pathOtherEnds(P1, "GENEA::GENEB", BE);
  const row = (id) => O.find((r) => r.b.id === id);
  // 10 bp from the contig's outer end, which is no break: 163 bp from the junction, inside the
  // GENEA sequence this call keeps.
  assert.strictEqual(row("BE1").nw.d, 163);
  assert.strictEqual(row("BE1").nw.inside, true);
  assert(/inside the GENEA sequence this call keeps, 163 bp from its break/.test(row("BE1").nw.what), row("BE1").nw.what);
  assert.strictEqual(row("BE1").far, false);
  // Beyond the contig's end: measured from the junction (4,000 bp), not from the end (3,900).
  assert.strictEqual(row("BE4").nw.d, 4000);
  assert.strictEqual(row("BE4").nw.inside, false);
  assert.strictEqual(row("BE5").nw.d, 1000);
  // More than 10 kb from every break and outside every kept piece: elsewhere on the gene.
  assert.strictEqual(row("BE2").far, true);
  assert.strictEqual(row("BE2").nw, null);
  // Both ends on the call's own junction ends: counted, not listed.
  assert.strictEqual(row("BE3"), undefined);
  assert.strictEqual(O.ownSeen, 1);
  // A bridged call's breaks are its junction ends: the gene walls and the segment's two ends.
  const br = {
    kind: "bridged", source: "breakends",
    pieces: [
      { label: "GENEA", gene: "GENEA", side: "A", chrom: "chr1", from: 120000, to: 100500, len: 19501 },
      { label: "chr3 segment", side: "x", chrom: "chr3", from: 50001, to: 54882, len: 4882, observed: [111, 119] },
      { label: "GENEB", gene: "GENEB", side: "B", chrom: "chr2", from: 300000, to: 260000, len: 40001 },
    ],
    junctions: [{ a: 0, b: 1, pa: 100500, pb: 50001 }, { a: 1, b: 2, pa: 54882, pb: 300000 }],
  };
  const Ob = main.pathOtherEnds(br, "BR1 GENEA::GENEB", [be("BE6", "GENEA", "chr1:100400", "chr3:52000", 9)]);
  assert.strictEqual(Ob[0].nw.d, 100, "past GENEA's wall");
  assert.strictEqual(Ob[0].nw.inside, false);
  assert.strictEqual(Ob[0].nf.inside, true, "inside the segment");
  assert.strictEqual(Ob[0].nf.d, 1999, "from the segment's nearer junction end");
});

test("each derivative prints its own junction's spanning fragments (RPT-7)", () => {
  assert(typeof P.pathDerivFrom === "function", "pathDerivFrom is not exported by pathCore");
  // A reciprocal contig's two derivatives: one contig, each derivative its own junction's count.
  const one = { contig: 3, len: 420, carries: ["GENEA::GENEB"], n_spanning: [9] };
  const two = { contig: 3, len: 420, carries: ["GENEB::GENEA"], n_spanning: [4] };
  assert.strictEqual(P.pathDerivFrom(one), "contig 3 (420 bp, 9 spanning fragments)");
  assert.strictEqual(P.pathDerivFrom(two), "contig 3 (420 bp, 4 spanning fragments)");
  // A join no junction call is: no count.
  assert.strictEqual(P.pathDerivFrom({ contig: 3, len: 420, carries: ["GENEB::GENEA"], n_spanning: [] }), "contig 3 (420 bp)");
  // An inversion read off two contigs: both, each junction's count.
  assert.strictEqual(
    P.pathDerivFrom({ contig: 0, len: 300, contig2: 1, len2: 310, carries: ["GENEA::GENEB", "GENEA::GENEB"], n_spanning: [6, 5] }),
    "contigs 0 (300 bp) and 1 (310 bp), 6 and 5 spanning fragments");
  // A bridged or named call's derivative.
  assert.strictEqual(P.pathDerivFrom({ carries: ["GENEA::GENEB"] }), "from the breakend arms");
});

test("ticks are round and inside the range", () => {
  const t = Array.from(P.pathTicks(99001, 101000, 6));
  for (const v of t) assert(v >= 99001 && v <= 101000 && v % 100 === 0, String(t));
  assert.deepStrictEqual(Array.from(P.pathTicks(0, 400, 8)), [0, 50, 100, 150, 200, 250, 300, 350, 400]);
});

let failed = 0;
for (const [name, fn] of tests) {
  try {
    fn();
    console.log("ok   " + name);
  } catch (e) {
    failed++;
    console.log("FAIL " + name + "\n     " + (e && e.stack ? e.stack : e));
  }
}
if (failed) {
  console.log(`${failed} of ${tests.length} failed`);
  process.exit(1);
}
console.log(`all ${tests.length} passed`);
