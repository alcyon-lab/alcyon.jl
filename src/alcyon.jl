module alcyon

greet() = print("alcyon: a computational platform for algebra, combinatorics, geometry, number theory and optimization.")

# Submodules of alcyon

include("../packages/Symbolic/Symbolic.jl")   # subpackage packages/Symbolic (alcyon.Symbolic)
using .Symbolic
const Symbolics = Symbolic   # old name of alcyon.Symbolic, kept as an alias

include("Algebra.jl")
using .Algebra

# vendored SmithNormalForm.jl (MIT, Art), used by the cones of Geometry; also available as
# alcyon.LinearAlgebra.SmithNormalForm
include("../packages/SmithNormalForm/src/SmithNormalForm.jl")

# Geometry (cones) is loaded before LinearAlgebra, whose Polyhedral Omega algorithm uses it
include("../packages/Geometry/Geometry.jl")
using .Geometry

include("LinearAlgebra.jl")
using .LinearAlgebra

include("Polyhedra.jl")
using .Polyhedra

include("Combinatorics.jl")
using .Combinatorics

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



