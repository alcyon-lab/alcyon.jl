module alcyon

greet() = print("alcyon: a computational platform for algebra, combinatorics, geometry, number theory and optimization.")

# Submodules of alcyon

include("../packages/Symbolic/Symbolic.jl")   # subpackage packages/Symbolic (alcyon.Symbolic)
using .Symbolic
const Symbolics = Symbolic   # old name of alcyon.Symbolic, kept as an alias

include("../packages/Algebra/Algebra.jl")   # subpackage packages/Algebra (alcyon.Algebra)
using .Algebra
# public but not exported by alcyon.Algebra (Nemo exports the same names): alcyon.ZZ etc.
using .Algebra: ZZ, QQ, Group, Ring, Field

# alcyon.Arithmetic (packages/Arithmetic): real algebraic numbers, continued fractions, exact
# intervals. It needs the polynomials of alcyon.Algebra; the root-isolation algorithms of
# alcyon.Algebra.Polynomials.RootIsolation return its algebraic numbers, so they are loaded
# after it (second loading stage of alcyon.Algebra.Polynomials, also the aliases SLV, Milne,
# RootIsolationBranch).
include("../packages/Arithmetic/Arithmetic.jl")
Algebra.Polynomials._load_root_isolation()

# vendored SmithNormalForm.jl (MIT, Art), used by the cones of Geometry; also available as
# alcyon.LinearAlgebra.SmithNormalForm
include("../packages/SmithNormalForm/src/SmithNormalForm.jl")

# Geometry (cones) is loaded before LinearAlgebra, whose Polyhedral Omega algorithm uses it
include("../packages/Geometry/Geometry.jl")
using .Geometry

include("../packages/LinearAlgebra/LinearAlgebra.jl")   # subpackage packages/LinearAlgebra
using .LinearAlgebra

# alcyon.Polyhedra: deprecated alias module of the polyhedra of alcyon.Geometry (formerly
# src/Polyhedra.jl; consolidation step 3)
include("../packages/Geometry/compat.jl")
using .Polyhedra

# alcyon.Combinatorics (packages/Combinatorics; formerly src/Combinatorics.jl): lattice points
# and generating functions of polyhedra, LattE formats (consolidation step 4). It needs
# Geometry and LinearAlgebra. GFPolyhedraArithmetic's deprecated alias module is defined there
# and bound as alcyon.Geometry.GFPolyhedraArithmetic, its former path.
include("../packages/Combinatorics/Combinatorics.jl")
using .Combinatorics
Core.eval(Geometry, :(const GFPolyhedraArithmetic = $(Combinatorics.GFPolyhedraArithmetic)))

include("Optimization.jl")
using .Optimization

include("../packages/Citation/src/Citation.jl")   # subpackage packages/Citation
using .Citation
export Citation

include("../packages/MathData/src/MathData.jl")   # subpackage packages/MathData
export MathData

include("../packages/ComputationGraphs/ComputationGraphs.jl")   # subpackages in packages/ComputationGraphs
export ComputationGraphs

include("AI.jl")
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



