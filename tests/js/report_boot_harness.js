// Boot harness for the fusion report (audit 7 C7-102): runs a written report's page scripts
// against a stand-in DOM, then opens every call, and fails on any panel that throws.
//
//   node tests/js/report_boot_harness.js report.html [report.html ...]
//
// The page boots each panel in its own try/catch and logs a failure with console.error ("panel
// boot failed"), so a ReferenceError or a data-shape error in a branch only one call class
// reaches (C6-034: a bridged-only, named-only or call-less report) shows on the page and
// nowhere else. Here every console.error, every uncaught exception, and every exception from
// opening a call is a failure. The DOM is permissive (any property, any call, returns another
// stand-in), so what it catches is the script's own errors: names the page never declares, and
// REPORT fields a branch reads that the data does not have. Layout is not checked.
"use strict";
const fs = require("fs");
const vm = require("vm");

/** A stand-in for any DOM object: callable, constructible, every property another stand-in,
 *  assignable, iterable as empty, and a number (0) or string ("") where one is needed. */
function stub(name) {
  const store = new Map();
  const fn = function () {};
  return new Proxy(fn, {
    get(_, key) {
      if (store.has(key)) return store.get(key);
      if (key === Symbol.toPrimitive) return (hint) => (hint === "number" ? 0 : "");
      if (key === Symbol.iterator) return function* () {};
      if (key === "then") return undefined; // not a promise
      // Not a regular expression to String methods, and an empty form field.
      if (key === Symbol.match || key === Symbol.replace || key === Symbol.search || key === Symbol.split)
        return undefined;
      if (key === "value" || key === "textContent" || key === "innerHTML") return "";
      if (key === "checked" || key === "open" || key === "hidden") return false;
      if (key === "length") return 0;
      if (key === "toString" || key === "valueOf") return () => "";
      if (key === "getBoundingClientRect")
        return () => ({ x: 0, y: 0, left: 0, top: 0, right: 1000, bottom: 600, width: 1000, height: 600 });
      if (key === "getComputedTextLength") return () => 0;
      if (key === "querySelectorAll" || key === "getElementsByTagName" || key === "getElementsByClassName")
        return () => [];
      if (key === "getAttribute") return (a) => (store.has("@" + a) ? store.get("@" + a) : null);
      if (key === "setAttribute") return (a, v) => store.set("@" + a, String(v));
      if (key === "hasAttribute") return (a) => store.has("@" + a);
      if (key === "classList")
        return { add() {}, remove() {}, toggle() {}, contains: () => false };
      if (key === "dataset" || key === "style") {
        const o = {};
        store.set(key, o);
        return o;
      }
      const s = stub(name + "." + String(key));
      store.set(key, s);
      return s;
    },
    set(_, key, v) {
      store.set(key, v);
      return true;
    },
    apply() {
      return stub(name + "()");
    },
    construct() {
      return stub("new " + name);
    },
  });
}

function boot(file) {
  const html = fs.readFileSync(file, "utf8");
  const scripts = [...html.matchAll(/<script(?:\s[^>]*)?>([\s\S]*?)<\/script>/g)].map((m) => m[1]);
  const errors = [];
  const document = stub("document");
  document.documentElement = stub("documentElement");
  document.body = stub("body");
  const window = {};
  const sandbox = {
    window,
    document,
    navigator: { clipboard: undefined, userAgent: "node" },
    console: {
      log() {},
      info() {},
      warn() {},
      error: (...a) => errors.push(a.map((x) => (x && x.stack) || String(x)).join(" ")),
    },
    setTimeout: () => 0,
    clearTimeout() {},
    requestAnimationFrame: () => 0,
    addEventListener() {},
    removeEventListener() {},
    getComputedStyle: () => stub("computedStyle"),
    matchMedia: () => ({ matches: false, addEventListener() {} }),
    location: { hash: "", search: "" },
    history: { replaceState() {} },
    localStorage: { getItem: () => null, setItem() {} },
    devicePixelRatio: 1,
    innerWidth: 1200,
    innerHeight: 800,
    Intl,
  };
  Object.assign(window, sandbox);
  sandbox.self = window;
  const ctx = vm.createContext(sandbox);
  const run = (src, what) => {
    try {
      vm.runInContext(src, ctx, { filename: what });
    } catch (e) {
      errors.push(`${what}: ${(e && e.stack) || e}`);
    }
  };
  scripts.forEach((src, i) => run(src, `${file} script ${i}`));
  // Open every call, as a reviewer clicking down the cards does: each class's card, pileup and
  // genome path, by the page's own entry point.
  const keys = vm.runInContext(
    "typeof REPORT==='undefined'?[]:Object.keys(REPORT.align||{}).concat((REPORT.calls||[]).map(c=>c.evidence_key||c.key).filter(Boolean))",
    ctx
  );
  for (const k of [...new Set(keys)]) {
    run(
      `if(typeof selectCall==='function')selectCall(${JSON.stringify(k)});else if(typeof drawPileup==='function')drawPileup(${JSON.stringify(k)});`,
      `${file} open ${k}`
    );
  }
  return errors;
}

const files = process.argv.slice(2);
if (!files.length) {
  console.error("usage: node report_boot_harness.js report.html [...]");
  process.exit(2);
}
let failed = false;
for (const f of files) {
  const errors = boot(f);
  if (errors.length) {
    failed = true;
    console.log(`FAIL ${f}`);
    for (const e of errors) console.log("  " + e.split("\n").slice(0, 4).join("\n    "));
  } else {
    console.log(`ok   ${f}`);
  }
}
process.exit(failed ? 1 : 0);
