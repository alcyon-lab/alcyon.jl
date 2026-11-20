export const meta = {
  name: 'alcyon-reorg-review',
  description: 'Adversarially reviewed audit of the alcyon merge + reorganization (read-only)',
  phases: [
    { title: 'Find', detail: 'one auditor per dimension' },
    { title: 'Verify', detail: 'three independent refuters per finding' },
    { title: 'Critic', detail: 'what did the auditors miss?' },
    { title: 'Find-2', detail: 'auditors for the gaps the critic named' },
  ],
}

const RULES = `
You are auditing the Julia repository /home/zaf/Current/alcyon.jl, branch "merging" (HEAD = the final state).
READ-ONLY: never modify, create, delete, commit, checkout, stash, tag or push anything. Never read, write or cd outside /home/zaf/Current/alcyon.jl.
If you must run Julia, run it ONLY as  /home/zaf/Current/alcyon.jl/test/jl.sh <args>  (memory-capped, at most two at a time; it waits for a slot). Prefer small targeted checks, e.g.  test/jl.sh --project=. -e 'using alcyon; ...'  (loading alcyon takes ~1 min). Do NOT run the full test suite (Pkg.test), the docs build or test/check_all.sh: they are being run separately. Never call julia directly.
Background you can rely on: merge.md explains how the repo was assembled (several repositories merged with history into one package, then reorganized by mathematical concept). The git tag "merged-layout" is the state right after the merge, before the reorganization; every reorganization step did pure "git mv" commits before content changes, so "git log --follow <file>" and "git blame -C -C -C <file>" reach the original authors. CREDITS.md maps components to authors. test/integrity/runtests.jl checks file contents against merged-layout. Subpackages live in packages/<Concept>/ (module file <Concept>.jl, topic files, nested submodules, test/, scripts/, benchmarks/, data_generators/); src/ holds only alcyon.jl; docs in doc/ (doc/src/*.md, doc/make.jl, doc/citations.jl).
Report only findings you have actually checked (quote the evidence: file:line, command output, git output). A finding is something a maintainer would want to fix or know: lost code, wrong or missing credit, a test that doesn't test what it claims, a silent behaviour change, a broken path, a docs claim that is false, a layout violation. Not a finding: style preferences, things merge.md already documents as intentional, pre-existing upstream bugs that are recorded as @test_broken with a correct comment.
`

const FINDINGS = {
  type: 'object',
  properties: {
    findings: {
      type: 'array',
      items: {
        type: 'object',
        properties: {
          title: { type: 'string' },
          severity: { type: 'string', enum: ['high', 'medium', 'low'] },
          file: { type: 'string' },
          detail: { type: 'string' },
          evidence: { type: 'string' },
          suggested_fix: { type: 'string' },
        },
        required: ['title', 'severity', 'file', 'detail', 'evidence'],
      },
    },
    coverage_note: { type: 'string', description: 'what you checked and what you could not check' },
  },
  required: ['findings', 'coverage_note'],
}

const VERDICT = {
  type: 'object',
  properties: {
    refuted: { type: 'boolean' },
    reason: { type: 'string' },
    corrected_detail: { type: 'string', description: 'if the finding is real but imprecise, the corrected statement' },
  },
  required: ['refuted', 'reason'],
}

const DIMENSIONS = [
  { key: 'lost-code-geometry', prompt: `Dimension: NO CODE LOST, Geometry side. Compare the tag merged-layout with HEAD for everything that was under packages/Geometry at merged-layout (Alcyon's Point/Line/Vertex/Ray/Cone/Fan/Polyhedron/Polytope, MinkowskiDecomposition incl. Helpers/ChamberComplex/gui/benchmarks, GFPolyhedraArithmetic incl. Code/, Benchmarks/, Applications/, deprecated/, Purgatory/, PTOPO) and under src/MinkowskiDecomp + src/ChamberComplex. Method: list every function, type, const and macro defined at merged-layout (git show merged-layout:<file>, or git ls-tree -r merged-layout), then find each in HEAD (grep -rn across packages/, ext/, doc/), allowing documented renames (commit messages: git log merged-layout..HEAD --stat). Report every definition that is gone without a documented reason, every function whose body was changed beyond what the commit messages describe, and any data file or asset that code still references at an old path.` },
  { key: 'lost-code-algebra', prompt: `Dimension: NO CODE LOST, Algebra/Polynomials/Arithmetic side. Compare the tag merged-layout with HEAD for everything that was under packages/Algebra/Polynomials at merged-layout (SLV port: poly/upoly/subres/rootof/intervals/SLV.jl; Milne; RootIsolation (h sabri, standalone, with julia/src, julia/Test, julia/benchmark, graph/, mpsolve/); RootIsolationBranch (src, Test, benchmark)) and src/Algebra* + src/LinearAlgebra* + packages/LinearAlgebra (PolyhedralOmega=POGA, POGASymbolic, SmithNormalForm) + packages/Symbolic sources (src/Symbolics*, src/Init/Structures/Types/Util/Test.jl). Method: list every function/type defined at merged-layout, find each in HEAD (allowing documented renames in the commit messages), and report what is gone without a documented reason, what changed behaviour beyond the documented fixes, and whether the two RootIsolation copies that were "collapsed" really were byte-identical for every collapsed file (git show merged-layout:<pathA> | diff - <(git show merged-layout:<pathB>)).` },
  { key: 'credits', prompt: `Dimension: CREDITS. For every file under packages/, ext/ and doc/src: does its header (or docstring) name the right original authors? Check a representative sample of at least 25 files across all concepts against "git log --follow --format=%an <file>" and "git blame -C -C -C <file>" at HEAD, and against the authorship at tag merged-layout (git log --format=%an merged-layout -- <old path>). Also check CREDITS.md: every upstream contributor named in the git history of the imported repositories (git shortlog -sne merged-layout; also the authors of the subtree-merged histories: git log --format=%an fd40658^2, 4fb14dc^2, acdddcd^2, a87a387^2, e9709e3c^2, 2e1de3c4^2, c005357^2) appears in CREDITS.md; the vendored third-party licenses (SmithNormalForm MIT, POGA MIT, MinkowskiDecomposition GPL-3.0, thesis template MIT) are present at their new locations and referenced; docs pages generated from the removed READMEs still carry the credits those READMEs had (compare git show merged-layout:<README> or the step-5 state 'git show a343b427:<README>' with the doc/src page). Report every wrong, missing or weakened credit.` },
  { key: 'tests', prompt: `Dimension: TEST QUALITY. Read the test files (test/**, packages/**/test/**). Look for: vacuous tests (@test true, tests that only check that something is defined when the claim is about behaviour), tests that were weakened during the reorganization (compare with the versions at merged-layout: git show merged-layout:<old test path>), @test_broken whose comment is wrong or whose underlying bug was silently worked around in the test instead of the code, and every test marked "fixed in consolidation step N": confirm with git diff that the CODE changed to fix it (not just the test). Also check that every packages/**/test/runtests.jl is really reached from test/runtests.jl (follow the include chain) and that the layout test's exceptions (SEPARATE_SUITES, allowed src/ list) are justified. Report concrete problems with file:line.` },
  { key: 'semantics', prompt: `Dimension: SILENT BEHAVIOUR CHANGES in the consolidated code. Pick the consolidations with the highest risk and compare the HEAD implementation with the original at merged-layout: (1) PolyhedralCone/Ray in packages/Geometry/cones.jl vs POGA's Cone/Ray (merged-layout:packages/LinearAlgebra/PolyhedralOmega/src/Cone.jl) and Alcyon's Cone (merged-layout:packages/Geometry/src/Cone.jl): canonical form, equality ignoring sign, flip/isforward/primitive semantics, EliminateLastCoordinate, EnumerateFundamentalParallelepiped; (2) mgcd in Polynomials vs the original recursive algorithm (merged-layout:packages/Geometry/PTOPO/src/PTOPO.jl or the step-3 curves.jl at 0f7769dc:packages/Geometry/curves.jl); (3) Sturm and Vincent in packages/Algebra/Polynomials/RootIsolation vs h sabri's originals (merged-layout:packages/Algebra/Polynomials/RootIsolation/julia/src/{Sturm,Vincent}); (4) Milne's solveMilne vs the step-2 input; (5) the Minkowski "tol" fix; (6) alcyon.Symbolic.Value arithmetic vs POGA's Value (free/bound symbol handling); (7) the rational generating function conversions (to_fraction/poga_string must equal POGA's ComputeRationalFunction outputs). Where it is cheap, run both versions on a small input through test/jl.sh and compare. Report every behaviour difference that is not described in a commit message, test comment or merge.md.` },
  { key: 'layout-docs', prompt: `Dimension: LAYOUT STANDARD AND DOCUMENTATION. (a) Every folder under packages/ follows the standard (module file <Name>.jl defining module Name, topic files, nested submodules with the same pattern, test/runtests.jl, scripts/ benchmarks/ data_generators/ for non-loaded code, no src/, no Project.toml except script/benchmark/archive environments, no README.md); check test/layout.jl actually enforces each rule and find violations it misses. (b) Docs: read doc/src/*.md and doc/make.jl, doc/citations.jl. For each page: are the module paths and examples correct for HEAD (run a few examples through test/jl.sh --project=. -e 'using alcyon; ...' including at least one per concept page)? Are credits present? Is anything from the removed READMEs missing on the pages (compare with git show a343b427:packages/<X>/README.md for several X)? (c) Citations: for each cite("DBLP:...") call in packages/ (grep), does the cited paper match what the function implements? Does doc/src/refs.bib contain that key with a plausible entry? Does doc/citations.jl attribute each call to the right function? Report false claims, wrong paths, missing credits, wrong citations, and layout violations.` },
  { key: 'paths-data-hygiene', prompt: `Dimension: PATHS, DATA AND REPOSITORY HYGIENE. (a) Every path string in code, scripts, benchmarks and data_generators under packages/ (grep for joinpath, @__DIR__, "data/", ".json", ".rat", ".pol", ".col", ".ine", readdir, open(, include(): does it resolve relative to where the code lives, or to the documented working directory? Report dead paths. (b) data/: everything under data/ is listed in test/integrity/data_manifest.tsv (compare file lists), no data file lives outside data/ (find packages/ -type f with data extensions), and the manifest has no entries for missing files. (c) Hygiene: tracked files that should not be (editor/OS files, build outputs, lock files, Manifest.toml outside allowed places, large binaries added by the reorganization), .gitignore sanity, absolute paths or machine-specific values in tracked files (grep /home/), leftover TODO markers introduced by the reorganization (git diff merged-layout..HEAD | grep '^+.*TODO'), duplicate files (same content in two places: compare hashes of tracked files), and the git state: branch merging, tag merged-layout, no commits on main after 81fc730, nothing in _incoming/ tracked. Report concrete problems.` },
]

const LENSES = [
  { key: 'skeptic', prompt: (f) => `Try to REFUTE this audit finding about /home/zaf/Current/alcyon.jl (HEAD of branch merging). Check the evidence yourself (files, git, and if cheap a targeted Julia check via test/jl.sh). Default to refuted=true if the evidence does not hold up or the claim is imprecise in a way that changes its conclusion.\n\nFinding: ${f.title}\nSeverity claimed: ${f.severity}\nFile: ${f.file}\nDetail: ${f.detail}\nEvidence: ${f.evidence}` },
  { key: 'intent', prompt: (f) => `Is this audit finding about /home/zaf/Current/alcyon.jl actually an INTENTIONAL, DOCUMENTED decision rather than a problem? Read merge.md, CREDITS.md, the relevant commit messages (git log --follow / git log -S) and test comments. refuted=true if the behaviour is documented as intended, is a pre-existing upstream limitation already recorded as @test_broken with a correct comment, or is explicitly out of scope per merge.md. Otherwise refuted=false, and if the finding is real but imprecise, give the corrected statement.\n\nFinding: ${f.title}\nFile: ${f.file}\nDetail: ${f.detail}\nEvidence: ${f.evidence}` },
  { key: 'reproduce', prompt: (f) => `REPRODUCE this audit finding about /home/zaf/Current/alcyon.jl independently, without trusting its evidence: re-derive it from the files and git (and a targeted Julia check via test/jl.sh when the claim is about behaviour). refuted=true if you cannot reproduce it or it is materially different from what is claimed.\n\nFinding: ${f.title}\nFile: ${f.file}\nDetail: ${f.detail}\nEvidence: ${f.evidence}` },
]

const MAX_PER_DIM = 12

async function verify(f, phase) {
  const votes = await parallel(LENSES.map(l => () =>
    agent(RULES + '\n' + l.prompt(f), { label: `verify:${l.key}:${f.title.slice(0, 40)}`, phase, schema: VERDICT })))
  const valid = votes.filter(Boolean)
  const notRefuted = valid.filter(v => !v.refuted).length
  const corrected = valid.map(v => v.corrected_detail).filter(Boolean)[0]
  return { ...f, votes: valid, survives: valid.length > 0 && notRefuted >= 2, corrected_detail: corrected }
}

async function audit(dim, phaseFind, phaseVerify) {
  const r = await agent(RULES + '\n' + dim.prompt, { label: `audit:${dim.key}`, phase: phaseFind, schema: FINDINGS })
  if (!r) return { dim: dim.key, coverage_note: 'auditor failed', findings: [] }
  const sorted = [...r.findings].sort((a, b) => ['high', 'medium', 'low'].indexOf(a.severity) - ['high', 'medium', 'low'].indexOf(b.severity))
  if (sorted.length > MAX_PER_DIM) log(`${dim.key}: ${sorted.length} findings, verifying the ${MAX_PER_DIM} most severe; dropped: ${sorted.slice(MAX_PER_DIM).map(f => f.title).join(' | ')}`)
  const verified = await parallel(sorted.slice(0, MAX_PER_DIM).map(f => () => verify(f, phaseVerify)))
  return { dim: dim.key, coverage_note: r.coverage_note, findings: verified.filter(Boolean) }
}

const round1 = await parallel(DIMENSIONS.map(d => () => audit(d, 'Find', 'Verify')))
const r1 = round1.filter(Boolean)
const survivors1 = r1.flatMap(d => d.findings.filter(f => f.survives))
log(`round 1: ${r1.flatMap(d => d.findings).length} findings, ${survivors1.length} survived verification`)

phase('Critic')
const critic = await agent(RULES + `
You are the COMPLETENESS CRITIC of an audit of this repository. The auditors covered these dimensions: ${DIMENSIONS.map(d => d.key).join(', ')}. Their coverage notes: ${JSON.stringify(r1.map(d => ({ dim: d.dim, note: d.coverage_note })))}. The findings that survived verification: ${JSON.stringify(survivors1.map(f => ({ title: f.title, file: f.file })))}.
What did they MISS? Think about: concepts or folders nobody checked, claims in merge.md or CREDITS.md nobody verified, imported repositories (see merge.md's list) whose content nobody traced, the deprecated alias modules, the package extensions (ext/), the data manifest, the Maple ports' fidelity claims, the generating-function type, the MathData client, the Citation scanner, scripts/benchmarks that nobody ran or parsed. Produce up to 4 NEW audit prompts (each a self-contained instruction like the ones above, naming files and methods) for gaps that could hide a real problem. Return {"prompts": [{"key": "...", "prompt": "..."}]}.`,
  { label: 'critic', phase: 'Critic', schema: { type: 'object', properties: { prompts: { type: 'array', items: { type: 'object', properties: { key: { type: 'string' }, prompt: { type: 'string' } }, required: ['key', 'prompt'] } } }, required: ['prompts'] } })

let r2 = []
if (critic && critic.prompts.length) {
  log(`critic asked for ${critic.prompts.length} more audits: ${critic.prompts.map(p => p.key).join(', ')}`)
  r2 = (await parallel(critic.prompts.slice(0, 4).map(d => () => audit(d, 'Find-2', 'Verify')))).filter(Boolean)
}
const survivors2 = r2.flatMap(d => d.findings.filter(f => f.survives))
log(`round 2: ${r2.flatMap(d => d.findings).length} findings, ${survivors2.length} survived`)

const all = [...survivors1, ...survivors2]
return {
  confirmed: all.map(f => ({ title: f.title, severity: f.severity, file: f.file, detail: f.corrected_detail || f.detail, evidence: f.evidence, suggested_fix: f.suggested_fix, votes: f.votes.map(v => (v.refuted ? 'refuted: ' : 'upheld: ') + v.reason) })),
  refuted: [...r1, ...r2].flatMap(d => d.findings.filter(f => !f.survives)).map(f => ({ title: f.title, file: f.file, reasons: f.votes.map(v => v.reason) })),
  coverage: [...r1, ...r2].map(d => ({ dim: d.dim, note: d.coverage_note })),
  critic_prompts: critic ? critic.prompts.map(p => p.key) : [],
}