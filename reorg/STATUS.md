# Work status (snapshot for resuming)

Temporary file: delete the `reorg/` folder when the work below is finished.
Branch: `merging` (never pushed; `main` is untouched at `81fc730`).
Tags: `merged-layout` (state right after the merge), `snapshot-placement-start` (state when
the concept-placement pass started).

## Done (all committed, all checks passing at f6bebcd1)

1. Merge of all repositories with history, data in `data/`, Maple ports (SLV, Milne, PTOPO).
2. Integration into `packages/` (tag `merged-layout`).
3. Reorganization by concept, steps 1-5 (Symbolic, cones, polynomials, Arithmetic,
   polytopes, curves, generating functions, Visualization, AI, layout check).
4. Docs step: Documenter site in `doc/`, subpackage READMEs turned into pages and removed,
   docstrings for all exports, citations via `alcyon.Citation` + DocumenterCitations.
5. `test/check_all.sh` passed end to end at f6bebcd1: integrity 465; root suite 3165 pass /
   13 broken / 0 fail; alternatives 38 / 5; docs 0 errors, 0 warnings.

See merge.md for the full story.

## In progress: concept-placement pass

A read-only audit (314 agents; result in `reorg/placement-audit.json`, keys `clear`,
`judgment_calls`, `rejected`) proposed moves; an agent is applying them, committing per
concept area (commits after `snapshot-placement-start`). The user's decisions:

1. Polyhedral Omega split by concept: `MacmahonLifting` and the coordinate elimination
   (`EliminateLastCoordinate`, `EliminateCoordinates`) are functions on cones ->
   `packages/Geometry/cones.jl`. The solving algorithm (`PolyhedralOmega`,
   `polyhedral_omega`, `solve(::LinearSystem{ZZ,NN})`) -> `packages/Combinatorics/
   polyhedral_omega.jl`. Old `alcyon.LinearAlgebra.*` paths stay as deprecated aliases.
2. POGASymbolic is MERGED into the single Polyhedral Omega (Symbolics output = conversion
   of the generating function); `alcyon.LinearAlgebra.POGASymbolic` stays as a deprecated
   alias; all its tests keep passing.
3. Brion `generating_function(P::Polytope)`, `tangent_cones`, `lattice_points`,
   `count_lattice_points(P)` -> Geometry. LattE file I/O stays in `Combinatorics/latte.jl`.
4. Apply all `clear` proposals and all `judgment_calls` with their recommended targets,
   EXCEPT: the split of `ParametricCurves.jl` (the user's earlier layout stands), proposals
   contradicting 1-3, and proposals that would create an unbreakable dependency cycle.

To resume: `git log --oneline snapshot-placement-start..HEAD` shows what is applied;
compare with `reorg/placement-audit.json` for what remains; check `git status` for
uncommitted edits (finish or discard them, then rerun the affected tests). Finish with
`test/check_all.sh` (all four checks must pass), update merge.md's "Concept-placement
pass" subsection, then delete `reorg/`.

## Still to do after the placement pass

- Merge/reorganization review (paused by the user to save tokens): the workflow script is
  in `reorg/review-workflow.js`; rerun it with fewer, narrower auditors (e.g. 3-4
  dimensions, one verifier each). Dimensions: lost code, credits, test quality, silent
  behaviour changes, layout+docs, paths/data/hygiene.
- Apply the confirmed review findings, rerun `test/check_all.sh`, report to the user.

## Environment notes

- Run Julia only via `test/jl.sh` (6 GB cap per process, at most 2 processes at a time,
  package depot in `.julia-depot/`, gitignored). Julia 1.12.6 (do not use juliaup overrides).
- Oscar and GLMakie are not installed (too heavy); the GLMakie extension is only
  parse/API-checked.
- dblp.org blocks automated clients from this machine (anti-bot challenge); citations are
  resolved via sparql.dblp.org and cached in `doc/src/refs.bib`.
- Never leave the repository folder; never push.
