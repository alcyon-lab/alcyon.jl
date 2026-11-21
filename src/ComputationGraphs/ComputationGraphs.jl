# alcyon.ComputationGraphs (src/ComputationGraphs): computation graphs and their editor.
#   graphs.jl   CompGraph (a computation graph: nodes with types, operations, annotations and
#               argument order), reading from / writing to the editor's JSON files, Python
#               code generation; was CompGraphEditor/src/json_to_graph.jl
#   editor.jl   startEditor(): the web editor (Genie web server; the body is in the package
#               extension ext/AlcyonGenieExt.jl); was CompGraphEditor/src/CompGraphEditor.jl
#   assets/     the editor page (editor.html), the empty graph (empty.json) and the graph
#               library loaded/ (were CompGraphEditor/src/ and CompGraphEditor/loaded/)
# Author: Haktan Bilgehan Dilber (alcyon-lab/alcyon.jl branch ComputationGraphs, GTU graduation
# project, 2023). Consolidation step 5 (2026): the subpackage CompGraphEditor
# (alcyon.ComputationGraphs.CompGraphEditor) became the topic files of this module; the old
# module name is kept as a deprecated alias module at the end of this file. See docs/src/ComputationGraphs/index.md (the documentation).

"""
    alcyon.ComputationGraphs

Computation graphs (`CompGraph`: nodes with a type INPUT / normal / OUTPUT / COMPOUND, an
operation and an annotation, edges with the argument order) read from and written to the JSON
files of the computation graph editor (`generate_graph`, `graph_to_file`, `graph_to_json`,
`graph_to_edges`, `graph_to_op`), Python code generation (`graph_to_code`), the graph library
(`loaded_graphs`, `assets/loaded/`), and the web editor itself (`startEditor`, with
`using Genie`). By Haktan Bilgehan Dilber.
"""
module ComputationGraphs

  import JSON
  import Graphs
  # alcyon integration: Genie is not loaded here. The web server, startEditor(), is in the
  # package extension ext/AlcyonGenieExt.jl, loaded by `using alcyon, Genie`.

  export startEditor, CompGraph, generate_graph, graph_to_code, graph_to_json, graph_to_file,
      graph_to_edges, graph_to_op, loaded_graphs

  # alcyon integration: the folder of the editor's own files (assets/editor.html,
  # assets/empty.json and the graph library assets/loaded/), so that they are found
  # independently of the working directory. Was EDITOR_DIR (the subpackage folder) until
  # consolidation step 5.
  const ASSETS_DIR = normpath(joinpath(@__DIR__, "assets"))
  const EDITOR_DIR = ASSETS_DIR     # deprecated name (the files were src/..., loaded/ below it)

  include("graphs.jl")
  include("editor.jl")

  """
      alcyon.ComputationGraphs.CompGraphEditor

  Deprecated alias module (consolidation step 5): the computation graph editor subpackage
  (packages/ComputationGraphs/CompGraphEditor, Haktan Bilgehan Dilber) is now
  alcyon.ComputationGraphs itself (graphs.jl, editor.jl, assets/). This module re-exports its
  old API; `EDITOR_DIR` is now the assets folder.
  """
  module CompGraphEditor
      using ..ComputationGraphs: ComputationGraphs, JSON, Graphs, ASSETS_DIR, EDITOR_DIR,
          startEditor, CompGraph, generate_graph, update_graph, add_to_graph, graph_to_code,
          graph_to_json, graph_to_file, graph_to_edges, graph_to_op, graph_to_str, loaded_graphs,
          operation
      export startEditor
  end

end # module ComputationGraphs
