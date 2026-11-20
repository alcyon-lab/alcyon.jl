# MathData

Programming interface from Alcyon to [math-data](https://github.com/zafeirakopoulos/math-data),
the repository of mathematical data written in the *Mathdata Language*.
A subpackage of Alcyon: use it as `alcyon.MathData` (module file `MathData.jl`, tests in
`test/runtests.jl`).

```julia
using alcyon
const MD = alcyon.MathData

# local data (e.g. data/math-data/ in this repository)
g = MD.read_col("data/math-data/local/third_party/GEOM100a.col")        # DIMACS graph
inst = MD.read_instance("data/math-data/local/third_party/GEOM100a.col_sparse_Graph.json")
MD.graph(inst)                  # -> MD.Graph (100 vertices, 1092 edges)
MD.adjacency_matrix(MD.graph(inst))
MD.read_definition("data/math-data/local/datastructures/graph.def")

# a math-data server (the web application, e.g. started with docker-compose)
s = MD.Server("http://0.0.0.0:5000")
MD.login!(s, "me@example.org", "password")    # or MD.Server(url; session = "<session cookie>")
MD.instances(s)                 # GET /data/api/instances
MD.instance(s, key)             # GET /data/api/instance/<key>   -> MD.Instance
MD.datastructures(s); MD.definitions(s); MD.definition(s, key); MD.pendings(s)
MD.validate(s, instance_key, datastructure_key)   # GET /mdl/api/validate/...
```

Supported conversions: all Graph datastructures of math-data (directed or not, edge and/or
vertex weighted, dense or sparse) to `MD.Graph`. Other datastructures (e.g. Univariate
Polynomial) are available as `MD.Instance` with the raw data in `inst.raw`.

The server client was written against the math-data source code (Flask app,
`md/views/data/views.py`, `md/views/mdl/views.py`, Flask-Security login). It is tested
against a mock server, not against a live math-data instance.

Tests: `test/jl.sh --project=. packages/MathData/test/runtests.jl` (from the repository root).

Written for Alcyon in 2026. math-data itself is by Zafeirakis Zafeirakopoulos and
contributors; see CREDITS.md.
