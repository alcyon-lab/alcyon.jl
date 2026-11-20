# The computation graph editor: `startEditor()`, a Genie web server serving the editor page
# (assets/editor.html) on port 8008.
#
# Part of alcyon.ComputationGraphs (module file packages/ComputationGraphs/ComputationGraphs.jl).
# Author: Haktan Bilgehan Dilber (alcyon-lab/alcyon.jl branch ComputationGraphs, 2023:
# src/CompGraphEditor.jl, the module file of the editor package). The file was
# packages/ComputationGraphs/CompGraphEditor/src/CompGraphEditor.jl until consolidation step 5
# (2026), moved with git mv; the module wrapper is gone (the code is part of
# alcyon.ComputationGraphs, CompGraphEditor is a deprecated alias module) and the body of
# startEditor() is the package extension ext/AlcyonGenieExt.jl (alcyon integration: Genie is
# not a dependency of alcyon), since the merge.

"""
    startEditor()

Start the computation graph editor web server on port 8008; type "stop" to stop it.
Needs Genie: `using alcyon, Genie` (alcyon package extension AlcyonGenieExt).
"""
function startEditor end
