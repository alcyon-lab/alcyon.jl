# alcyon.ComputationGraphs: computation graphs and their editor

Module file: `ComputationGraphs.jl`. Author: **Haktan Bilgehan Dilber** (GTU graduation project,
Fall 2022; the `ComputationGraphs` branch of https://gitlab.com/alcyon-lab/alcyon.jl, 2023).

| File / folder | Contents |
|---|---|
| `graphs.jl` | `CompGraph`; reading the editor's JSON graph files (`generate_graph`, `update_graph`, `add_to_graph`), writing them (`graph_to_file`, `graph_to_json`, `graph_to_edges`, `graph_to_op`), the graph library (`loaded_graphs`), Python code generation (`graph_to_code`) |
| `editor.jl` | `startEditor()`: the web editor (Genie web server on port 8008). The body is the package extension `ext/AlcyonGenieExt.jl`, loaded with `using alcyon, Genie` (Genie is not a dependency of alcyon) |
| `assets/` | `editor.html` (the editor page), `empty.json` (a new graph), `loaded/` (the graph library, e.g. `sqroot.json`); `ASSETS_DIR` |
| `test/runtests.jl` | tests of the graph code and of the extension (run by the root `test/runtests.jl`) |

Until consolidation step 5 (2026) this was the subpackage `CompGraphEditor`
(`packages/ComputationGraphs/CompGraphEditor/{src,loaded,test}`, module
`alcyon.ComputationGraphs.CompGraphEditor`); `alcyon.ComputationGraphs.CompGraphEditor` is now a
deprecated alias module of `alcyon.ComputationGraphs`.

## Computational Graph Editor (original README)

In order to start the editor:
    -Start Julia
    -`using alcyon, Genie` (the editor was a standalone package: activate its environment and `using CompGraphEditor`)
    -"startEditor()"
    -Click given address to launch editor in browser (Web server start and first connection may take some time)
    -Write "stop" in order to stop the editor

For detailed information on usage following demonstration videos can be seen:

- General usage:  https://youtu.be/M1lUs0plHVY
- Compound nodes: https://youtu.be/BpsHz7NXTmk

Editor usage: red nodes are the input nodes, blue nodes the intermediary normal nodes, green
nodes the output nodes, yellow nodes the compound nodes (loaded graphs of the library). Uploaded
graph files and `payload.txt` are written to the working directory.

## Credits

- **Haktan Bilgehan Dilber**: everything here (`graphs.jl`, `editor.jl`, `assets/`, the
  extension `ext/AlcyonGenieExt.jl`).
- alcyon integration (merge, 2026): the Genie server body moved to the package extension, the
  file paths made independent of the working directory, the tests. Consolidation step 5: the
  standard subpackage layout.
