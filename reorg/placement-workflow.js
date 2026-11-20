export const meta = {
  name: 'alcyon-concept-placement',
  description: 'Audit whether every definition lives in the right mathematical concept (read-only)',
  phases: [
    { title: 'Audit', detail: 'one auditor per concept folder + cross-cutting auditors' },
    { title: 'Challenge', detail: 'two independent challengers per proposed move' },
    { title: 'Critic', detail: 'gaps' },
    { title: 'Audit-2', detail: 'auditors for the gaps' },
  ],
}

const RULES = `
You are auditing the Julia repository /home/zaf/Current/alcyon.jl, branch "merging" (HEAD). The question of this audit: IS EVERYTHING PLACED ACCORDING TO ITS MATHEMATICAL CONCEPT? The user's principle: "organize by mathematical concept rather than by where the code came from"; e.g. "Geometry/cones.jl should have the functionality related to cones (definition, evaluation, generating function, combination of cones, ...)". Examples of misplacement that were already caught: polynomial helpers (mgcd, content, normalize) living in the curves file instead of Algebra/Polynomials; drawing code living in Geometry instead of Visualization.
READ-ONLY: never modify, create, delete, commit, checkout, stash, tag or push anything. Never read, write or cd outside /home/zaf/Current/alcyon.jl. If you must run Julia, run it ONLY as /home/zaf/Current/alcyon.jl/test/jl.sh <args> (memory-capped, at most two at a time); prefer grep/Read; never run the full test suite or the docs build; never call julia directly.
Layout: packages/<Concept>/<Concept>.jl is the module file; one <topic>.jl per sub-concept; nested submodules <Sub>/<Sub>.jl; test/, scripts/, benchmarks/, data_generators/, archive/ hold code the module never loads; src/alcyon.jl sets the load order (Citation, Symbolic, Algebra, SmithNormalForm, Arithmetic, Geometry, LinearAlgebra, Combinatorics, Visualization, ...). merge.md ("Reorganization by mathematical concept") and the module docstrings describe the intended concept of each folder. Deprecated alias modules (alcyon.Polyhedra, alcyon.Symbolics, Geometry.PTOPO, Geometry.MinkowskiDecomposition, Geometry.GFPolyhedraArithmetic, LinearAlgebra.POGA, Polynomials.SLV/Milne/RootIsolationBranch) are compatibility shims: judge the real definitions, not the aliases.
For each definition (type, function, const, macro) ask: what concept is it about? Is that the concept of the folder and the topic file it lives in? If not, where should it be (an existing topic file, or a new one, in which concept folder)? Also flag: a topic file that mixes two concepts (should be split), two folders implementing the same concept (should be unified), a concept with no home (needs a new folder/file), and names that misdescribe the concept (e.g. a file named after a project or an author rather than a concept; a module named after a tool). Keep algorithm files (Polyhedral Omega, Minkowski decomposition, Milne, Sturm, Vincent, PTOPO, chamber complex, Brion) as algorithms that live with the concept they compute on; their helper functions that are really about another concept belong with that concept.
Report only what you have checked by reading the code (quote file:line and the definition). Do not report things merge.md documents as deliberately left (e.g. alternatives/ and archive/ are historical code kept unloaded).
`

const MOVES = {
  type: 'object',
  properties: {
    proposals: {
      type: 'array',
      items: {
        type: 'object',
        properties: {
          name: { type: 'string', description: 'definition(s) concerned, e.g. "Box2D" or "RootIsolation.getConvergents and ContinuedFraction helpers"' },
          from: { type: 'string', description: 'current file (and line)' },
          to: { type: 'string', description: 'proposed file (existing or new), with the concept folder' },
          kind: { type: 'string', enum: ['move', 'split-file', 'unify-duplicates', 'new-home', 'rename'] },
          reason: { type: 'string' },
          confidence: { type: 'string', enum: ['clear', 'judgment-call'] },
          dependencies: { type: 'string', description: 'what references it; load-order consequences' },
        },
        required: ['name', 'from', 'to', 'kind', 'reason', 'confidence'],
      },
    },
    well_placed_note: { type: 'string', description: 'what you checked and found correctly placed' },
  },
  required: ['proposals', 'well_placed_note'],
}

const VERDICT = {
  type: 'object',
  properties: {
    refuted: { type: 'boolean' },
    reason: { type: 'string' },
    corrected_proposal: { type: 'string', description: 'if the move is right in spirit but the target is wrong, the corrected target/reason' },
  },
  required: ['refuted', 'reason'],
}

const CONCEPTS = [
  { key: 'symbolic', prompt: 'Audit packages/Symbolic (every file). Also decide: do Constraint/CaseCondition/IndexSet/Case (piecewise structures) belong in Symbolic, or in another concept? Does anything in Symbolic really belong in Algebra?' },
  { key: 'algebra', prompt: 'Audit packages/Algebra top level (Algebra.jl, structures.jl, symbols.jl, backends.jl, rational_functions.jl). Is a rational generating function an Algebra concept, or Combinatorics? Are the number-set symbols (NN, ZZ, QQ, ...) placed right relative to Arithmetic?' },
  { key: 'polynomials', prompt: 'Audit packages/Algebra/Polynomials (every file except the RootIsolation subfolder): rings, univariate, multivariate, subresultants, conversions, printing, compat, sparse_interpolation, sparse_determinants. Is sparse interpolation a polynomial concept or a Combinatorics/LinearAlgebra one? Are there helpers about intervals, numbers or linear algebra hiding here?' },
  { key: 'rootisolation', prompt: 'Audit packages/Algebra/Polynomials/RootIsolation (descartes, sturm, vincent, polynomial_utility, bivariate, milne, RootIsolation.jl, plus benchmarks/, data_generators/, scripts/ at the placement level). Is each helper about root isolation? What in polynomial_utility.jl belongs in Polynomials proper, in Arithmetic (numbers, continued fractions), or in LinearAlgebra? Is Milne (bivariate systems) in the right place?' },
  { key: 'arithmetic', prompt: 'Audit packages/Arithmetic (real_algebraic_numbers, continued_fractions, intervals, numbers). Is everything here about numbers/arithmetic? Are there polynomial algorithms hiding in real_algebraic_numbers.jl that belong in Polynomials, or geometry (Box2D) that belongs elsewhere? Does any other folder define interval/number concepts that should be here?' },
  { key: 'linearalgebra', prompt: 'Audit packages/LinearAlgebra (LinearAlgebra.jl, matrix.jl, linear_system.jl, symbolic_matrix.jl, polyhedral_omega.jl, POGASymbolic/, SmithNormalForm/, scripts/). Is Polyhedral Omega a linear-algebra concept (linear Diophantine systems) or a Geometry/Combinatorics one? Are its helpers (MacmahonLifting, substitutions, CallableRationalFunction) placed with the right concept? Is POGASymbolic a concept or a backend variant that should live as a backend of the same algorithm?' },
  { key: 'geometry', prompt: 'Audit packages/Geometry top level (points, lines, vertices, abstract_polyhedra, cones, polyhedra_backend, polyhedra, polytopes, fans, minkowski_decomposition, chamber_complex, compat, Geometry.jl). For cones.jl especially: is everything in it about cones (the user wants all cone functionality there), and is anything there about generating functions or symbolic substitution that belongs elsewhere? Is the chamber complex a Geometry concept? Are the Polyhedra.jl backend helpers placed right?' },
  { key: 'curves', prompt: 'Audit packages/Geometry/Curves (Curves.jl, ParametricCurves.jl, ImplicitCurves.jl). Is everything in ParametricCurves.jl about parametric curves/their topology? Look for polynomial, interval, numeric or drawing helpers that belong in Polynomials, Arithmetic or Visualization.' },
  { key: 'combinatorics', prompt: 'Audit packages/Combinatorics (Combinatorics.jl, complexes.jl, generating_functions.jl, lattice_points.jl, latte.jl, compat.jl; archive/, benchmarks/, scripts/ at the placement level). Is LattE file I/O a Combinatorics concept or an IO concept? Are Brion-style generating functions of polytopes Combinatorics or Geometry? Is anything here a duplicate of Geometry/cones.jl or Algebra/rational_functions.jl?' },
  { key: 'visualization-ai-opt', prompt: 'Audit packages/Visualization, packages/AI and packages/Optimization. Is all drawing code in Visualization (grep the whole packages/ tree for svg, draw, plot, Makie, figure, color)? Is the AI code (autoencoders, ml_optimal_method) placed and named by concept? Is Optimization an empty shell that should hold something that lives elsewhere (e.g. linear optimization, LP-based pointedness checks in Geometry)?' },
  { key: 'io-tools', prompt: 'Audit packages/Citation, packages/MathData and packages/ComputationGraphs, and look across the whole packages/ tree for file-format and I/O code (JSON, LattE .rat/.ine, DIMACS .col, datasets, readers/writers). Should there be an IO concept folder (e.g. packages/IO with latte.jl, mathdata formats, dimacs)? Is MathData.Graph a graph concept that belongs with ComputationGraphs or a Combinatorics/graphs.jl? Are the tools (Citation, ComputationGraphs editor) rightly separate from mathematical concepts?' },
  { key: 'cross-cutting', prompt: 'Cross-cutting audit of the whole packages/ tree: (1) the same concept implemented in two places (grep for duplicate function names across folders: e.g. gcd/lcm helpers, interval types, box types, graph types, parsers, rank/determinant helpers, prime generation, evaluation functions, substitution); (2) topic files that mix concepts; (3) names of folders/files/modules that are project- or author-names rather than concepts (e.g. POGASymbolic, MathData, RootIsolationBranch aliases are fine as aliases, but real code should be named by concept); (4) the load order in src/alcyon.jl: does any concept depend on a "later" concept through a hack (e.g. _load_root_isolation, SmithNormalForm included at alcyon level), and what placement would remove the hack?' },
]

const LENSES = [
  { key: 'skeptic', prompt: (p) => `Challenge this placement proposal for /home/zaf/Current/alcyon.jl. Read the definition and its context. Is the CURRENT placement actually right by the concept principle (the code is about the concept of the folder/file it is in)? Is the proposed target a worse fit, or does the proposal misread what the code does? refuted=true if the current placement is defensible or the proposal is wrong; refuted=false if the move is right (give a corrected target if needed).\n\nProposal: ${p.name}\nFrom: ${p.from}\nTo: ${p.to}\nKind: ${p.kind}\nReason: ${p.reason}` },
  { key: 'feasibility', prompt: (p) => `Check the FEASIBILITY and CONSEQUENCES of this placement proposal for /home/zaf/Current/alcyon.jl: who references the definition (grep packages/, ext/, doc/, test/), would the move create a load-order problem (src/alcyon.jl order) or a dependency cycle between concept folders, would public names change (deprecated aliases needed), and does the target file/folder exist or need creating? refuted=true ONLY if the move is impossible or would make the concept structure worse (e.g. creates a cycle that cannot be broken by a reasonable split); otherwise refuted=false and describe exactly what the move entails (files, includes, aliases).\n\nProposal: ${p.name}\nFrom: ${p.from}\nTo: ${p.to}\nKind: ${p.kind}\nReason: ${p.reason}\nDependencies noted by the auditor: ${p.dependencies || 'none given'}` },
]

const MAX_PER_AUDIT = 14

async function challenge(p, phase) {
  const votes = (await parallel(LENSES.map(l => () =>
    agent(RULES + '\n' + l.prompt(p), { label: `challenge:${l.key}:${p.name.slice(0, 40)}`, phase, schema: VERDICT })))).filter(Boolean)
  const survives = votes.length === 2 && votes.every(v => !v.refuted)
  return { ...p, votes, survives, corrected: votes.map(v => v.corrected_proposal).filter(Boolean)[0] }
}

async function audit(c, phaseA, phaseC) {
  const r = await agent(RULES + '\n' + c.prompt, { label: `audit:${c.key}`, phase: phaseA, schema: MOVES })
  if (!r) return { concept: c.key, well_placed_note: 'auditor failed', proposals: [] }
  const props = r.proposals.slice(0, MAX_PER_AUDIT)
  if (r.proposals.length > MAX_PER_AUDIT) log(`${c.key}: ${r.proposals.length} proposals, challenging the first ${MAX_PER_AUDIT}; dropped: ${r.proposals.slice(MAX_PER_AUDIT).map(p => p.name).join(' | ')}`)
  const challenged = (await parallel(props.map(p => () => challenge(p, phaseC)))).filter(Boolean)
  return { concept: c.key, well_placed_note: r.well_placed_note, proposals: challenged }
}

const r1 = (await parallel(CONCEPTS.map(c => () => audit(c, 'Audit', 'Challenge')))).filter(Boolean)
const s1 = r1.flatMap(d => d.proposals.filter(p => p.survives))
log(`round 1: ${r1.flatMap(d => d.proposals).length} proposals, ${s1.length} survived both challengers`)

phase('Critic')
const critic = await agent(RULES + `
You are the COMPLETENESS CRITIC of this placement audit. Concepts audited: ${CONCEPTS.map(c => c.key).join(', ')}. Their notes on what was found well placed: ${JSON.stringify(r1.map(d => ({ concept: d.concept, note: d.well_placed_note })))}. Surviving proposals: ${JSON.stringify(s1.map(p => ({ name: p.name, from: p.from, to: p.to })))}.
What was NOT examined? Think of: ext/ (extensions), test helper code that is really library code, scripts/benchmarks that contain reusable library functions, concept names in the module docstrings vs the contents, the generated docs pages' section structure vs the folders, the alias modules hiding misplaced real code, data_generators that are really algorithms. Produce up to 3 NEW audit prompts (self-contained, naming files and methods) for gaps that could hide a real misplacement. Return {"prompts": [{"key": "...", "prompt": "..."}]}.`,
  { label: 'critic', phase: 'Critic', schema: { type: 'object', properties: { prompts: { type: 'array', items: { type: 'object', properties: { key: { type: 'string' }, prompt: { type: 'string' } }, required: ['key', 'prompt'] } } }, required: ['prompts'] } })

let r2 = []
if (critic && critic.prompts.length) {
  log(`critic asked for ${critic.prompts.length} more audits: ${critic.prompts.map(p => p.key).join(', ')}`)
  r2 = (await parallel(critic.prompts.slice(0, 3).map(c => () => audit(c, 'Audit-2', 'Challenge')))).filter(Boolean)
}
const s2 = r2.flatMap(d => d.proposals.filter(p => p.survives))
log(`round 2: ${r2.flatMap(d => d.proposals).length} proposals, ${s2.length} survived`)

const all = [...s1, ...s2]
return {
  clear: all.filter(p => p.confidence === 'clear').map(p => ({ name: p.name, from: p.from, to: p.corrected || p.to, kind: p.kind, reason: p.reason, entails: p.votes.map(v => v.reason) })),
  judgment_calls: all.filter(p => p.confidence !== 'clear').map(p => ({ name: p.name, from: p.from, to: p.corrected || p.to, kind: p.kind, reason: p.reason, notes: p.votes.map(v => v.reason) })),
  rejected: [...r1, ...r2].flatMap(d => d.proposals.filter(p => !p.survives)).map(p => ({ name: p.name, from: p.from, to: p.to, reasons: p.votes.map(v => (v.refuted ? 'refuted: ' : 'upheld: ') + v.reason) })),
  well_placed: [...r1, ...r2].map(d => ({ concept: d.concept, note: d.well_placed_note })),
}