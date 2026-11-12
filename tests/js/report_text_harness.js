// Unit harness for the report's text exports: `pileupText` (src/fusion_report_template.html),
// the per-block pileup that "Copy all metrics" puts on the clipboard, on synthetic contigs. Run:
// node tests/js/report_text_harness.js (`cargo test` runs it when node is on PATH). Exits
// non-zero on the first failure.
//
// pileupText lives in the page's main script, which draws into a DOM at load; the harness
// evaluates only the function and the few page constants it reads, so a name the function uses
// that the page never declares surfaces here as the ReferenceError the page would throw.
"use strict";
const fs = require("fs");
const path = require("path");
const vm = require("vm");
const assert = require("assert");

const html = fs.readFileSync(path.join(__dirname, "..", "..", "src", "fusion_report_template.html"), "utf8");
// One top-level declaration of the template, from its first line up to the line that closes it.
function decl(start, end) {
  const i = html.indexOf(start);
  assert(i >= 0, `${start} not found in the template`);
  const j = html.indexOf(end, i);
  assert(j > i, `end of ${start} not found`);
  return html.slice(i, j + end.length);
}
const src = [
  decl("const UNAMB=", ";}\n"),
  decl("function baseCmp(", ";}\n"),
  decl("const PILE_W=", ";"),
  decl("function pileupText(", "\n  return out;\n}\n"),
  "this.pileupText = pileupText;",
].join("\n");
const sandbox = {};
vm.runInNewContext(src, sandbox);
const pileupText = sandbox.pileupText;

// A 160 bp contig (two 100-column blocks) and one fragment covering it end to end.
const seq = "ACGT".repeat(40);
const L = seq.length;
const contig = (extra) => Object.assign({
  genetrack: "",
  ga: "GENEA",
  gb: "GENEB",
  a_right: false,
  n_frag_aligned: 1,
  frags: [{ spans: true, mates: [{ start: 0, aln: seq }] }],
}, extra);
// The fragment's row in each block, by block start.
function rowsByBlock(lines) {
  const out = {};
  let block = null;
  for (const l of lines) {
    if (l.startsWith("contig    ")) block = block == null ? 0 : block + 100;
    if (l.startsWith("#0")) out[block] = l;
  }
  return out;
}

const tests = [];
const test = (name, fn) => tests.push([name, fn]);

test("a junction span both genes spell: the export is written and the span's block flags the fragment", () => {
  const lines = pileupText(contig({ junction: 120, jx_span: { from: 118, to: 124, kind: "shared" } }), seq, L);
  assert(lines.some((l) => l.startsWith("junction") && l.includes("6 bp both genes spell")), "the span is drawn");
  const rows = rowsByBlock(lines);
  assert(rows[100] && rows[100].endsWith("[spans junction]"), `block 100: ${rows[100]}`);
  assert(rows[0] && !rows[0].includes("[spans junction]"), `block 0: ${rows[0]}`);
});

test("a junction span neither gene spells: the same", () => {
  const lines = pileupText(contig({ junction: 40, jx_span: { from: 38, to: 42, kind: "novel" } }), seq, L);
  const rows = rowsByBlock(lines);
  assert(rows[0] && rows[0].endsWith("[spans junction]"), `block 0: ${rows[0]}`);
  assert(rows[100] && !rows[100].includes("[spans junction]"), `block 100: ${rows[100]}`);
});

test("a point junction (no span) marks only its own block", () => {
  const lines = pileupText(contig({ junction: 130 }), seq, L);
  assert(lines.some((l) => l.startsWith("junction") && l.includes("^ GENEA|GENEB @130")), "the caret is drawn");
  const rows = rowsByBlock(lines);
  assert(rows[100] && rows[100].endsWith("[spans junction]"), `block 100: ${rows[100]}`);
  assert(rows[0] && !rows[0].includes("[spans junction]"), `block 0: ${rows[0]}`);
});

test("a fragment that does not span is never flagged", () => {
  const A = contig({ junction: 120, jx_span: { from: 118, to: 124, kind: "shared" } });
  A.frags[0].spans = false;
  const lines = pileupText(A, seq, L);
  assert(!lines.some((l) => l.includes("[spans junction]")), "no flag");
});

// A main-script function the call card uses, loaded when its test runs, so a missing one fails
// that test alone.
function mainFn(name) {
  const i = html.indexOf(`\nfunction ${name}(`);
  assert(i >= 0, `${name} not found in the template`);
  const j = html.indexOf("\nfunction ", i + 1);
  const sb = {};
  vm.runInNewContext(html.slice(i, j) + `\nthis.f = ${name};`, sb);
  return sb.f;
}

test("the card's spanning-floor flag and floor pill read every listed junction (S2)", () => {
  const flags = mainFn("cardFloorFlags");
  // No listed junction clears the gate: the flag, and the pill (one junction) not shown.
  let f = flags([{ representative: true, junction_pass: false }]);
  assert.strictEqual(f.none, true);
  // The representative below the gate with a gated junction behind it: no flag, and the pill
  // does not claim every listed junction cleared the gate.
  f = flags([{ representative: true, junction_pass: false }, { junction_pass: true }]);
  assert.strictEqual(f.none, false, "a listed junction clears the gate");
  assert(!/every junction listed here cleared/.test(f.pill), f.pill);
  assert(/did not reach --min-junction-spanning-molecules/.test(f.pill), f.pill);
  // Every listed junction clears it: the pill says so.
  f = flags([{ representative: true, junction_pass: true }, { junction_pass: true }]);
  assert.strictEqual(f.none, false);
  assert(/every junction listed here cleared/.test(f.pill), f.pill);
  // A gated junction heading the list (an unoriented one can) and an ungated one behind it.
  f = flags([{ representative: true, junction_pass: true }, { junction_pass: false }]);
  assert.strictEqual(f.none, false);
  assert(!/every junction listed here cleared/.test(f.pill), f.pill);
  // Nothing listed: no flag.
  assert.strictEqual(flags([]).none, false);
});

let failed = 0;
for (const [name, fn] of tests) {
  try {
    fn();
    console.log(`ok   ${name}`);
  } catch (e) {
    failed++;
    console.log(`FAIL ${name}\n     ${e && e.stack || e}`);
  }
}
if (failed) {
  console.log(`${failed} of ${tests.length} failed`);
  process.exit(1);
}
console.log(`${tests.length} passed`);
