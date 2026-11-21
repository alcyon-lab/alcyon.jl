# Computation graphs

```@meta
CurrentModule = alcyon.ComputationGraphs
```

`alcyon.ComputationGraphs` (`src/ComputationGraphs/`) holds computation graphs and their
web editor, by **Haktan Bilgehan Dilber** (GTU graduation project, Fall 2022; the
`ComputationGraphs` branch of https://gitlab.com/alcyon-lab/alcyon.jl, 2023).

| File / folder | Contents |
|---|---|
| `graphs.jl` | [`CompGraph`](@ref); reading the editor's JSON graph files ([`generate_graph`](@ref), `update_graph`, `add_to_graph`), writing them ([`graph_to_file`](@ref), [`graph_to_json`](@ref), [`graph_to_edges`](@ref), [`graph_to_op`](@ref)), the graph library ([`loaded_graphs`](@ref)), Python code generation ([`graph_to_code`](@ref)) |
| `editor.jl` | [`startEditor`](@ref)`()`: the web editor (Genie web server on port 8008). The body is the package extension `ext/AlcyonGenieExt.jl`, loaded with `using alcyon, Genie` (Genie is not a dependency of alcyon) |
| `assets/` | `editor.html` (the editor page), `empty.json` (a new graph), `loaded/` (the graph library, e.g. `sqroot.json`); `ASSETS_DIR` |
| `test/ComputationGraphs/runtests.jl` | tests of the graph code and of the extension (run by the root `test/runtests.jl`) |

Until consolidation step 5 (2026) this was the subpackage `CompGraphEditor`
(`packages/ComputationGraphs/CompGraphEditor/{src,loaded,test}`, module
`alcyon.ComputationGraphs.CompGraphEditor`); `alcyon.ComputationGraphs.CompGraphEditor` is now a
[deprecated alias module](../user-guide/deprecated.md) of `alcyon.ComputationGraphs`.

## The computational graph editor

To start the editor:

1. start Julia and run `using alcyon, Genie` (the editor was a standalone package: there, one
   activated its environment and ran `using CompGraphEditor`);
2. run `startEditor()`;
3. click the given address to launch the editor in the browser (the web server start and the
   first connection may take some time);
4. write `stop` to stop the editor.

For detailed information on usage, see the demonstration videos:

- General usage: https://youtu.be/M1lUs0plHVY
- Compound nodes: https://youtu.be/BpsHz7NXTmk

Editor usage: red nodes are the input nodes, blue nodes the intermediary normal nodes, green
nodes the output nodes, yellow nodes the compound nodes (loaded graphs of the library). Uploaded
graph files and `payload.txt` are written to the working directory.

```julia
using alcyon.ComputationGraphs
g = generate_graph(joinpath(ComputationGraphs.ASSETS_DIR, "loaded", "sqroot.json"))
graph_to_code(g, "sqroot")        # Python code of the graph
graph_to_file(g)                  # the editor's JSON format (a Dict)
```

## The Genie extension

`ext/AlcyonGenieExt.jl` is a package extension of alcyon, loaded when Genie is loaded next to
alcyon (`using alcyon, Genie`). It holds the Genie web server of the editor: the body of
`startEditor()`, moved there from the editor package's module file so that alcyon itself does
not depend on Genie. The routes serve the editor page (`assets/editor.html`), a new graph
(`assets/empty.json`) and the graph library (`assets/loaded/`), receive uploaded graph files and
return the generated Python code; the paths are relative to the assets folder instead of the
working directory, while uploaded files and `payload.txt` are still written to the working
directory. The root test suite tests the extension with Genie installed in the test environment.

## Credits

- **Haktan Bilgehan Dilber**: everything here (`graphs.jl`, `editor.jl`, `assets/`, the
  extension `ext/AlcyonGenieExt.jl`).
- alcyon integration (merge, 2026): the Genie server body moved to the package extension, the
  file paths made independent of the working directory, the tests. Consolidation step 5: the
  standard subpackage layout.

## API

```@docs
Main.alcyon.ComputationGraphs
```

```@autodocs
Modules = [Main.alcyon.ComputationGraphs]
Filter = t -> !(t isa Module)
```
