# Substitution of Symbolics.jl variables in cone entries.
# Author: İsmail Tapan, POGASymbolic (POGA's `symbolic.jl` branch), src/SymbolicUtils.jl.
# Consolidation step 1: substitute_vector/substitute_ray/substitute_cone are shared with POGA
# in alcyon.Geometry (packages/Geometry/cones.jl); only the substitution of one Num entry is
# specific to this module and is added as a method of Geometry.substitute_entry.
using Symbolics

Geometry.substitute_entry(x::Num, subs) = Symbolics.value(Symbolics.substitute(x, subs))
