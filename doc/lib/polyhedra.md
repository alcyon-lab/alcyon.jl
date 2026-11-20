# Polyhedra

The polyhedra of alcyon are in `alcyon.Geometry` (packages/Geometry: `polyhedra.jl`,
`polytopes.jl`, `fans.jl`, `cones.jl`); `alcyon.Polyhedra` is a deprecated alias module.

## Abstract Polyhedral Complex

## Abstract Polyhedron

## Cone

`alcyon.Polyhedra.Cone` is a deprecated alias of `alcyon.Geometry.PolyhedralCone` (packages/Geometry/cones.jl).

```@docs
alcyon.Geometry.PolyhedralCone
alcyon.Geometry.isforward(::alcyon.Geometry.PolyhedralCone)
alcyon.Geometry.flip!(::alcyon.Geometry.PolyhedralCone)
alcyon.Polyhedra.addtest(::Integer, ::Integer)
```



## Fan

`alcyon.Polyhedra.Fan` is a deprecated alias of `alcyon.Geometry.PolyhedralFan`.

```@docs
alcyon.Geometry.PolyhedralFan
alcyon.Geometry.normal_fan
```

## Polyhedron

```@docs
alcyon.Geometry.Polyhedron
```

## Polytope

```@docs
alcyon.Geometry.Polytope
alcyon.Geometry.faces
alcyon.Geometry.f_vector
```

## Ray

## Vertex
