#!/usr/bin/env node
// Fails when the documentation has drifted from the code it describes.
//
//   node scripts/check-docs.mjs
//
// AGENTS.md lists what a change has to update. This script checks the parts of that
// contract that a program can check: every physics kind has its example, page, tests,
// README row, an Implemented or Experimental row in docs/CAPABILITIES.md and a section
// there that links its page and gives the same status, and an llms.txt entry that links
// its page; no Implemented or Experimental row, capability
// section or llms.txt physics-kind entry names a kind that does not exist;
// every output is documented; every crate is described; versions quoted in prose match
// the manifests; links resolve, including every link and anchor of llms.txt; published
// READMEs use absolute links; and every page with Rust examples is compiled by
// docs/doctests.rs. Only Node.js built-ins are used.
import { existsSync, readdirSync, readFileSync, statSync } from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";

const root = fileURLToPath(new URL("../", import.meta.url));
const problems = [];
const problem = (message) => problems.push(message);
const exists = (file) => existsSync(path.join(root, file));
const missing = new Set();
/** The text of a file, or an empty string and one reported problem when it is missing. */
function read(file) {
  if (!exists(file)) {
    if (!missing.has(file)) problem(`${file} is missing`);
    missing.add(file);
    return "";
  }
  return readFileSync(path.join(root, file), "utf8").replaceAll("\r\n", "\n");
}

function requireFile(file, why) {
  if (!exists(file) && !missing.has(file)) {
    missing.add(file);
    problem(`${file} is missing (${why})`);
  }
  return exists(file);
}

const snake = (name) => name.replace(/([a-z0-9])([A-Z])/g, "$1_$2").toLowerCase();
const kebab = (name) => snake(name).replaceAll("_", "-");

/** Variant names of `pub enum <name>` in a Rust source file. */
function enumVariants(file, name) {
  const match = new RegExp(`pub enum ${name} \\{\\n([\\s\\S]*?)\\n\\}`).exec(read(file));
  if (!match) {
    problem(`${file}: pub enum ${name} not found; update scripts/check-docs.mjs`);
    return [];
  }
  return [...match[1].matchAll(/^ {4}([A-Z][A-Za-z0-9]*)\b/gm)].map((variant) => variant[1]);
}

// ---- Markdown files of the repository --------------------------------------------------
// Build output, and every hidden directory except .github.
const SKIP_DIRS = new Set(["target", "node_modules", "npm", "pkg", "dist", "runs"]);
const skipped = (entry) => SKIP_DIRS.has(entry) || (entry.startsWith(".") && entry !== ".github");
function markdownFiles(dir = "") {
  const found = [];
  for (const entry of readdirSync(path.join(root, dir))) {
    const file = path.posix.join(dir, entry);
    if (statSync(path.join(root, file)).isDirectory()) {
      if (!skipped(entry)) found.push(...markdownFiles(file));
    } else if (entry.endsWith(".md")) {
      found.push(file);
    }
  }
  return found.sort();
}
const pages = markdownFiles();
const prose = (file) => read(file).replace(/^```[\s\S]*?^```/gm, "");

// ---- Physics kinds ---------------------------------------------------------------------
const kinds = enumVariants("crates/caekit/src/model.rs", "Physics");
if (kinds.length === 0) problem("crates/caekit/src/model.rs: enum Physics has no variants");
const readme = read("README.md");
const references = read("scripts/verify-reference-cases.mjs");
const cliTests = read("crates/caekit-cli/tests/reference_cases.rs");
for (const variant of kinds) {
  const kind = snake(variant);
  const page = `docs/physics/${kebab(variant)}.md`;
  const example = `examples/${kind}.json`;
  if (requireFile(example, `reference model of physics kind ${kind}`)) {
    const model = JSON.parse(read(example));
    if (model.physics?.kind !== kind) problem(`${example}: physics.kind is ${model.physics?.kind}, expected ${kind}`);
  }
  if (requireFile(page, `physics page of kind ${kind}`)) {
    if (!read(page).includes(`\`${kind}\``) && !read(page).includes(`"${kind}"`)) problem(`${page} never names the kind \`${kind}\``);
    if (!read(page).includes(example)) problem(`${page} does not show how to run ${example}`);
  }
  requireFile(`crates/caekit/tests/${kind}.rs`, `library tests of physics kind ${kind}`);
  if (!read("crates/caekit/tests/model_identity.rs").includes(`"../../../examples/${kind}.json"`)) {
    problem(`crates/caekit/tests/model_identity.rs does not freeze the digest of ${example}`);
  }
  if (!read("crates/caekit/tests/direct_agreement.rs").includes(`"../../../examples/${kind}.json"`)) {
    problem(`crates/caekit/tests/direct_agreement.rs does not compare the direct solver on ${example}`);
  }
  if (!readme.includes(`(${page})`) || !readme.includes(`\`${kind}\``)) {
    problem(`README.md: the physics table has no row for \`${kind}\` that links ${page}`);
  }
  if (!new RegExp(`^  ${kind}\\(report, label\\) \\{`, "m").test(references)) {
    problem(`scripts/verify-reference-cases.mjs has no analytical reference for ${kind}`);
  }
  if (!cliTests.includes(`check_and_run("${kind}.json")`)) {
    problem(`crates/caekit-cli/tests/reference_cases.rs does not run ${kind}.json`);
  }
  const crateReadme = read("crates/caekit/README.md");
  if (!crateReadme.includes(`\`${kind}\``)) problem(`crates/caekit/README.md: the physics table has no row for \`${kind}\``);
}
const known = new Set(kinds.map(snake));

// ---- Capabilities and the index for AI tools -------------------------------------------
// docs/CAPABILITIES.md advertises a kind in any table row that has a cell holding only
// `kind` and a cell starting with Implemented or Experimental; padding and emphasis are
// ignored. Each capability also has a section whose text says `physics.kind` is `kind`.
const capabilities = read("docs/CAPABILITIES.md");
const cells = (line) => line.trim().replace(/^\||\|$/g, "").split("|").map((cell) => cell.trim().replace(/^[*_]+|[*_]+$/g, "").trim());
const advertised = new Map();
for (const line of capabilities.split("\n").filter((line) => line.trimStart().startsWith("|"))) {
  const row = cells(line);
  const kind = row.map((cell) => /^`([a-z0-9_]+)`$/.exec(cell)?.[1]).find(Boolean);
  const status = row.map((cell) => /^(Implemented|Experimental)\b/.exec(cell.replace(/[*_]/g, ""))?.[1]).find(Boolean);
  if (kind && status) advertised.set(kind, status);
}
for (const kind of advertised.keys()) {
  if (!known.has(kind)) problem(`docs/CAPABILITIES.md lists \`${kind}\` as ${advertised.get(kind)}, but no physics kind has that name`);
}
const sections = new Map();
// A section ends at the next heading of level 1, 2 or 3. Code fenced with ``` at the start
// of a line is ignored (prose()), so a shell comment inside it is not taken for a heading.
for (const section of prose("docs/CAPABILITIES.md").split(/^### /m).slice(1).map((text) => text.split(/^#{1,2} /m)[0])) {
  for (const [, kind] of section.matchAll(/`physics\.kind` is `([a-z0-9_]+)`/g)) {
    if (!known.has(kind)) problem(`docs/CAPABILITIES.md describes \`physics.kind\` \`${kind}\`, but no physics kind has that name`);
    sections.set(kind, section);
  }
}
// llms.txt lists each kind under "## Physics kinds" as "- [kind](url of its physics page)".
const llms = read("llms.txt");
const llmsKinds = new Map();
const llmsPhysics = /^## Physics kinds\n([\s\S]*?)(?=^## |(?![\s\S]))/m.exec(llms)?.[1] ?? "";
for (const [, name, url] of llmsPhysics.matchAll(/^- \[([^\]]+)\]\(([^)\s]+)\)/gm)) {
  if (!known.has(name)) problem(`llms.txt lists the physics kind ${name}, which does not exist`);
  llmsKinds.set(name, url);
}
for (const variant of kinds) {
  const kind = snake(variant);
  const page = `docs/physics/${kebab(variant)}.md`;
  if (!advertised.has(kind)) problem(`docs/CAPABILITIES.md: no table row gives \`${kind}\` an Implemented or Experimental status`);
  if (!sections.has(kind)) problem(`docs/CAPABILITIES.md has no section that says \`physics.kind\` is \`${kind}\``);
  else {
    if (!sections.get(kind).includes(`(physics/${kebab(variant)}.md)`)) problem(`docs/CAPABILITIES.md: the section of \`${kind}\` does not link ${page}`);
    const statusOf = (row) => /^(Implemented|Experimental|Planned)\b/.exec((row[1] ?? "").replace(/[*_]/g, ""))?.[1];
    const statusRow = sections.get(kind).split("\n").filter((line) => line.trimStart().startsWith("|")).map(cells).find((row) => row[0] === "Status" && statusOf(row));
    const sectionStatus = statusRow && statusOf(statusRow);
    if (advertised.has(kind) && sectionStatus !== advertised.get(kind)) {
      problem(`docs/CAPABILITIES.md: the table gives \`${kind}\` the status ${advertised.get(kind)}, its section ${sectionStatus ?? "none"}`);
    }
  }
  if (!llmsKinds.has(kind)) problem(`llms.txt does not list the physics kind ${kind} under "## Physics kinds"`);
  else if (!llmsKinds.get(kind).split(/[#?]/)[0].endsWith(`/${page}`)) problem(`llms.txt links ${kind} to ${llmsKinds.get(kind)}, not to ${page}`);
}
// llms.txt uses absolute URLs, which tools fetch directly; each must name a file of this
// checkout, and an anchor must name a heading of that file. Inline links (with or without a
// title), reference definitions and autolinks are all checked, and any other URL is an error.
const repositoryUrl = /^https:\/\/(?:raw\.githubusercontent\.com\/caekit\/caekit\/master|github\.com\/caekit\/caekit\/(?:blob|tree)\/master)\/([^#?]+)(?:\?[^#]*)?(?:#(.*))?$/;
const llmsTargets = new Set([
  ...[...llms.matchAll(/\]\((\S+?)(?: "[^"]*")?\)/g)].map((match) => match[1]),
  ...[...llms.matchAll(/^\[(?!\^)[^\]]+\]:\s*<?([^\s>]+)>?/gm)].map((match) => match[1]),
  ...[...llms.matchAll(/<(https?:[^>\s]+)>/g)].map((match) => match[1]),
]);
const unlisted = llms.replace(/\]\(\S+?(?: "[^"]*")?\)|^\[(?!\^)[^\]]+\]:\s*<?[^\s>]+>?|<https?:[^>\s]+>/gm, "");
for (const [url] of unlisted.matchAll(/https?:\/\/[^\s)>"]+/g)) {
  problem(`llms.txt contains ${url} outside a link that this script can check`);
}
for (const target of llmsTargets) {
  const [, file, anchor] = repositoryUrl.exec(target) ?? [];
  if (!file) problem(`llms.txt links ${target}; link files of this repository on its master branch`);
  else if (!exists(file)) problem(`llms.txt links ${target}, but ${file} does not exist`);
  else if (anchor && file.endsWith(".md") && !anchors(file).has(anchor)) problem(`llms.txt links ${target}: ${file} has no heading with the anchor #${anchor}`);
}
for (const entry of readdirSync(path.join(root, "examples"))) {
  if (entry.endsWith(".json") && !known.has(path.basename(entry, ".json"))) problem(`examples/${entry} matches no physics kind`);
}
for (const entry of readdirSync(path.join(root, "docs", "physics"))) {
  if (entry.endsWith(".md") && !known.has(path.basename(entry, ".md").replaceAll("-", "_"))) {
    problem(`docs/physics/${entry} matches no physics kind`);
  }
}

// ---- Outputs ---------------------------------------------------------------------------
const modelPage = read("docs/model.md");
for (const variant of enumVariants("crates/caekit-types/src/quantity.rs", "Output")) {
  if (!modelPage.includes(`\`${snake(variant)}\``)) problem(`docs/model.md does not describe the output \`${snake(variant)}\``);
}

// ---- Workspace crates ------------------------------------------------------------------
const manifest = read("Cargo.toml");
const members = [...(/^members = \[\n([\s\S]*?)\n\]/m.exec(manifest)?.[1] ?? "").matchAll(/"([^"]+)"/g)].map((member) => member[1]);
if (members.length === 0) problem("Cargo.toml: workspace members not found; update scripts/check-docs.mjs");
const architecture = read("docs/ARCHITECTURE.md");
const publishedReadmes = [];
for (const member of members.filter((member) => member.startsWith("crates/"))) {
  const name = path.posix.basename(member);
  const crateReadme = `${member}/README.md`;
  if (requireFile(crateReadme, `README of the package ${name}`)) publishedReadmes.push(crateReadme);
  if (!readme.includes(`\`${name}\``)) problem(`README.md: the workspace table does not list \`${name}\``);
  if (!architecture.includes(`\`${name}\``)) problem(`docs/ARCHITECTURE.md does not describe \`${name}\``);
}

// ---- Versions quoted in prose ----------------------------------------------------------
const msrv = /^rust-version = "([^"]+)"/m.exec(manifest)?.[1];
if (!msrv) problem("Cargo.toml: rust-version not found");
const workflow = read(".github/workflows/verify.yml");
const nodeVersions = new Set([...workflow.matchAll(/node-version: "(\d+)"/g)].map((match) => match[1]));
if (nodeVersions.size !== 1) problem(`.github/workflows/verify.yml uses several Node.js versions: ${[...nodeVersions].join(", ")}`);
const [node] = nodeVersions;
for (const page of pages) {
  const text = read(page);
  for (const [, quoted] of text.matchAll(/\bRust (\d+\.\d+)(?:\.\d+)?\b(?! \()/g)) {
    // A page may name the toolchain a measurement was taken with; that is not the MSRV.
    if (quoted !== msrv && !/\bwith Ubuntu\b|\bmeasured\b/i.test(text.slice(Math.max(0, text.indexOf(`Rust ${quoted}`) - 200), text.indexOf(`Rust ${quoted}`) + 200))) {
      problem(`${page} names Rust ${quoted}; Cargo.toml declares rust-version ${msrv}`);
    }
  }
  for (const [, quoted] of text.matchAll(/cargo \+(\d+\.\d+)\.\d+ /g)) {
    if (quoted !== msrv) problem(`${page} runs cargo +${quoted}; Cargo.toml declares rust-version ${msrv}`);
  }
  for (const [, quoted] of text.matchAll(/Node\.js (\d+)/g)) {
    if (quoted !== node && !/\bNode\.js \d+ or newer\b/.test(text)) problem(`${page} names Node.js ${quoted}; CI uses ${node}`);
  }
}

// ---- Links -----------------------------------------------------------------------------
// GitHub heading anchors: lower case, punctuation dropped, spaces to hyphens.
function anchors(file) {
  const seen = new Map();
  const result = new Set();
  for (const [, heading] of prose(file).matchAll(/^#{1,6} +(.+?) *#*$/gm)) {
    const base = heading
      .replace(/\[([^\]]*)\]\([^)]*\)/g, "$1")
      .replace(/[`*_]/g, "")
      .toLowerCase()
      .replace(/[^\p{L}\p{N} _-]/gu, "")
      .replaceAll(" ", "-");
    const count = seen.get(base) ?? 0;
    seen.set(base, count + 1);
    result.add(count === 0 ? base : `${base}-${count}`);
  }
  return result;
}
for (const page of pages) {
  for (const [, target] of prose(page).matchAll(/\[[^\]]*\]\(([^)\s]+)(?: "[^"]*")?\)/g)) {
    if (/^(https?:|mailto:)/.test(target)) continue;
    if (publishedReadmes.includes(page)) {
      problem(`${page} links ${target}: a README published to a registry must use absolute URLs`);
      continue;
    }
    const [file, anchor] = target.split("#");
    const resolved = file === "" ? page : path.posix.normalize(path.posix.join(path.posix.dirname(page), file));
    if (resolved.startsWith("..") || !exists(resolved)) {
      problem(`${page} links ${target}, which does not exist`);
    } else if (anchor && resolved.endsWith(".md") && !anchors(resolved).has(anchor)) {
      problem(`${page} links ${target}: ${resolved} has no heading with the anchor #${anchor}`);
    }
  }
}

// ---- Rust examples are compiled --------------------------------------------------------
const doctests = read("docs/doctests.rs");
for (const page of pages) {
  if (!/^```rust/m.test(read(page))) continue;
  // The README of the caekit crate is its crate documentation and is tested there.
  if (page === "crates/caekit/README.md") {
    if (!read("crates/caekit/src/lib.rs").includes('include_str!("../README.md")')) {
      problem("crates/caekit/src/lib.rs must include ../README.md as the crate documentation");
    }
    continue;
  }
  const include = path.posix.relative("docs", page);
  if (!doctests.includes(`include_str!("${include}")`)) {
    problem(`${page} has Rust examples that nothing compiles: add include_str!("${include}") to docs/doctests.rs`);
  }
}
for (const [, include] of doctests.matchAll(/include_str!\("([^"]+)"\)/g)) {
  if (!exists(path.posix.normalize(path.posix.join("docs", include)))) problem(`docs/doctests.rs includes ${include}, which does not exist`);
}

// ---- Files that every change relies on -------------------------------------------------
if (requireFile("CHANGELOG.md", "release notes come from it") && !/^## \[Unreleased\]$/m.test(read("CHANGELOG.md"))) {
  problem("CHANGELOG.md has no '## [Unreleased]' section");
}
// CLAUDE.md imports AGENTS.md and may add one section on conversation with the maintainer,
// with no further heading or import; rules for code and documentation live in AGENTS.md alone.
if (
  requireFile("CLAUDE.md", "it points Claude Code at AGENTS.md") &&
  !/^@AGENTS\.md\n(\n## Talking with the maintainer\n(?![\s\S]*\n {0,3}[#@])[\s\S]*)?$/.test(read("CLAUDE.md").trim() + "\n")
) {
  problem("CLAUDE.md must contain '@AGENTS.md' and at most the section '## Talking with the maintainer': the rules live in AGENTS.md");
}
for (const file of ["AGENTS.md", "CONTRIBUTING.md", "SECURITY.md", "docs/ARCHITECTURE.md", "docs/CAPABILITIES.md", "docs/RELEASING.md", "docs/ROADMAP.md", "docs/VISION.md", "docs/examples.md", "docs/model.md", "docs/provenance.md", "docs/python.md", "docs/wasm.md", "llms.txt"]) {
  requireFile(file, "AGENTS.md refers to it");
}

if (problems.length > 0) {
  console.error(`check-docs: ${problems.length} problem${problems.length === 1 ? "" : "s"}\n`);
  for (const message of problems) console.error(`  - ${message}`);
  process.exit(1);
}
console.log(`check-docs: ${pages.length} pages, ${kinds.length} physics kinds and ${members.length} workspace members are consistent`);
