# alcyon, the root module (src/alcyon.jl). Authors: Sena Erdoğan and Zafeirakis Zafeirakopoulos
# (gitlab.com/alcyon-lab/alcyon.jl, branch `dev`; the merge and reorganization of 2026 by
# Zafeirakis Zafeirakopoulos). The authors of the submodules are in their headers and CREDITS.md.
module alcyon

greet() = print("alcyon: a computational platform for algebra, combinatorics, geometry, number theory and optimization.")

# Submodules of alcyon. Every submodule is a folder src/<Module>/ with its module file
# <Module>.jl (consolidation steps 1-5, 2026; in packages/<Module>/ until the layout
# restructure of 2026, which replicated the module tree in src/, test/, docs/src/,
# benchmarks/ and scripts/); the load order below follows the dependencies.

# alcyon.Citation (src/Citation) is loaded first: it has no dependency inside alcyon, and
# every subpackage may `using ..Citation: cite` to cite the papers it implements inside its
# functions (`cite("DBLP:…")`, a no-op unless citations are enabled; the documentation lists
# them by function).
include("Citation/Citation.jl")   # submodule src/Citation
using .Citation
export Citation

# alcyon.Certification (src/Certification): proofs of correctness, in Lean (the project lean/),
# of the results of alcyon's computations. Loaded right after Citation for the same reason: it
# has no dependency inside alcyon, and every subpackage may add the certificates of its
# functions (`Certification.certificate(::typeof(f), result, args...)`).
include("Certification/Certification.jl")   # submodule src/Certification
export Certification

# (The module alcyon.Symbolic, src/Symbolic, and its deprecated alias alcyon.Symbolics were
# removed in 2026: its Value merged with the tag Symbolic{D} into the symbolic values
# alcyon.Arithmetic.Symbolic{D}, bound here as alcyon.Symbolic; the expression utilities are in
# alcyon.Arithmetic, the piecewise structures in alcyon.Functions.)

include("Algebra/Algebra.jl")   # submodule src/Algebra (alcyon.Algebra)
using .Algebra
# public but not exported by alcyon.Algebra (Nemo exports the same names): alcyon.ZZ etc.
using .Algebra: ZZ, QQ, Group, Ring, Field

# alcyon.Arithmetic (src/Arithmetic): real algebraic numbers, continued fractions, exact
# intervals. It needs the polynomials of alcyon.Algebra; the root-isolation algorithms of
# alcyon.Algebra.Polynomials.RootIsolation return its algebraic numbers, so they are loaded
# after it (second loading stage of alcyon.Algebra.Polynomials, also the aliases SLV, Milne,
# RootIsolationBranch).
include("Arithmetic/Arithmetic.jl")
using .Arithmetic: Symbolic   # alcyon.Symbolic{D}: the symbolic values (2026)
Algebra.Polynomials._load_root_isolation()

# alcyon.Functions (src/Functions, 2026): piecewise (case) definitions. It needs the expression
# utilities of alcyon.Arithmetic; alcyon.LinearAlgebra's SymbolicMatrix needs its cases.
include("Functions/Functions.jl")
using .Functions

# alcyon.LinearAlgebra (src/LinearAlgebra): matrices, linear systems and the vendored
# SmithNormalForm. Loaded before Geometry, whose cones use the Smith normal form; Polyhedral
# Omega, which needs the cones, is its second loading stage, after Geometry (2026).
include("LinearAlgebra/LinearAlgebra.jl")   # submodule src/LinearAlgebra
using .LinearAlgebra
# alcyon.SmithNormalForm: deprecated binding of alcyon.LinearAlgebra.SmithNormalForm (until the
# concept-placement pass it was included here, before Geometry, for the load order)
const SmithNormalForm = LinearAlgebra.SmithNormalForm

include("Geometry/Geometry.jl")
using .Geometry
# second loading stage of alcyon.LinearAlgebra: Polyhedral Omega (`solve` on linear Diophantine
# systems), which needs the cones of alcyon.Geometry (2026)
LinearAlgebra._load_polyhedral_omega()

# alcyon.Polyhedra: deprecated alias module of the polyhedra of alcyon.Geometry (formerly
# src/Polyhedra.jl; consolidation step 3)
include("Geometry/compat.jl")
using .Polyhedra

# alcyon.Combinatorics (src/Combinatorics; formerly src/Combinatorics.jl): lattice points
# and generating functions of polyhedra, LattE formats (consolidation step 4). It needs Geometry and LinearAlgebra. GFPolyhedraArithmetic's
# deprecated alias module is defined there and bound as alcyon.Geometry.GFPolyhedraArithmetic,
# its former path.
include("Combinatorics/Combinatorics.jl")
using .Combinatorics
Core.eval(Geometry, :(const GFPolyhedraArithmetic = $(Combinatorics.GFPolyhedraArithmetic)))
# (The deprecated binding alcyon.LinearAlgebra.MacmahonLifting, the former path of
# MacmahonLifting, moved to alcyon.Geometry in the concept-placement pass, is made by
# src/LinearAlgebra/polyhedral_omega.jl since 2026, which imports it from Geometry. The bindings
# of the former paths of Polyhedral Omega and of the alias modules of the upstream package
# names were removed in 2026: Polyhedral Omega is `solve(::LinearSystem{ZZ,NN})`,
# alcyon.LinearAlgebra.)
# Deprecated bindings of two functions of alcyon.Algebra that moved to modules loaded later
# (concept-placement pass): count_lattice_points (alcyon.Geometry, with the lattice points of
# polytopes) and latte_string (alcyon.Combinatorics, with the LattE parser). Not exported.
Core.eval(Algebra, quote
    const count_lattice_points = $(Geometry.count_lattice_points)
    const latte_string = $(Combinatorics.latte_string)
end)

# alcyon.Visualization (src/Visualization; consolidation step 5): drawing data, SVG output
# and the plotting backends (package extensions) for the objects of alcyon.Geometry (curves,
# polytopes, cones, fans, Minkowski decompositions). Loaded after Geometry, which it draws.
# The deprecated alias module alcyon.Geometry.PTOPO exported `draw` and `draw_svg` (the
# drawing of the PTOPO port, now in Visualization); they are bound here.
include("Visualization/Visualization.jl")
using .Visualization
Core.eval(Geometry.PTOPO, :(const draw = $(Visualization.draw)))
Core.eval(Geometry.PTOPO, :(const draw_svg = $(Visualization.draw_svg)))

# alcyon.Optimization (src/Optimization): integer optimization, `solve(S, f, values)` (a method
# of alcyon.LinearAlgebra.solve, by Polyhedral Omega with an objective row; 2026). It needs
# Combinatorics (Polyhedral Omega) and Geometry (the cones).
include("Optimization/Optimization.jl")   # submodule src/Optimization
using .Optimization

include("MathData/MathData.jl")   # submodule src/MathData
export MathData

include("ComputationGraphs/ComputationGraphs.jl")   # submodule src/ComputationGraphs
export ComputationGraphs

include("AI/AI.jl")   # submodule src/AI (alcyon.AI)
using .AI

#function tet(n)
#    return n+1
#end
#op = Operation(tet,(Algebra.Associative,))
#v = Vertex([0,1])
#cone=Cone([[1,0],[0,1]],[1,1],[true,true])

A = [[1,1,1],[2,1,3],[0,1,2]]
b = [1,2,3]
e = [true,true,true]

#cone = Cone(A,b)
#println(cone)
end # module
