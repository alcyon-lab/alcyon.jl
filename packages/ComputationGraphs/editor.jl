module CompGraphEditor

  import JSON
  import Graphs
  # alcyon integration: Genie is not loaded here. The web server, startEditor(), is in the
  # package extension ext/AlcyonGenieExt.jl, loaded by `using alcyon, Genie`.

  export startEditor

  include("json_to_graph.jl")

  # alcyon integration: folder of this subpackage (holds src/editor.html, src/empty.json and
  # the graph library loaded/), so that files are found independently of the working directory.
  const EDITOR_DIR = normpath(joinpath(@__DIR__, ".."))

  """
      startEditor()

  Start the computation graph editor web server on port 8008; type "stop" to stop it.
  Needs Genie: `using alcyon, Genie` (alcyon package extension AlcyonGenieExt).
  """
  function startEditor end
end # module CompGraphEditor
