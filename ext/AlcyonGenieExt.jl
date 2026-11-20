# Package extension of alcyon, loaded when Genie is loaded next to alcyon (`using alcyon, Genie`).
#
# Holds the Genie web server of alcyon.ComputationGraphs (Haktan Bilgehan Dilber,
# alcyon-lab/alcyon.jl branch ComputationGraphs): the body of `startEditor()`, moved here
# from packages/ComputationGraphs/CompGraphEditor/src/CompGraphEditor.jl (since consolidation
# step 5 packages/ComputationGraphs/editor.jl holds the stub) so that alcyon itself does not
# depend on Genie. Paths to the editor's own files (assets/editor.html, assets/empty.json,
# assets/loaded/; they were src/editor.html, src/empty.json, loaded/ of the subpackage) are
# relative to the assets folder instead of the working directory; uploaded files and
# payload.txt are still written to the working directory.
module AlcyonGenieExt

  import JSON
  import Graphs
  import Genie

  using Genie
  using Genie.Router
  using Genie.Renderer, Genie.Renderer.Html, Genie.Renderer.Json, Genie.Requests

  using alcyon.ComputationGraphs: ComputationGraphs, ASSETS_DIR, CompGraph,
      generate_graph, update_graph, add_to_graph, graph_to_code, graph_to_json, graph_to_file,
      graph_to_edges, graph_to_op, loaded_graphs

  function ComputationGraphs.startEditor()



    global cGraph = CompGraph()


    f = open(joinpath(ASSETS_DIR, "editor.html"), "r")   # alcyon integration: was CWD-relative
        editorString=read(f,String)
        close(f)


    form = """
    <body style="background-color:lightgray;">
    <style>
    .center {
      margin: auto;
      width: 60%;
      border: 3px solid #73AD21;
      padding: 10px;
    }
    </style>
    <link rel="stylesheet" href="https://cdn.jsdelivr.net/npm/bootstrap@4.3.1/dist/css/bootstrap.min.css" integrity="sha384-ggOyR0iXCbMQv3Xipma34MD+dH/1fQ784/j6cY/iJTQUOhcWr7x9JvoRxT2MZw1T" crossorigin="anonymous">
    <div class="card" class="center" style="width: 30rem;text-align: center;margin: auto; padding-top: 50px;">
      <div class="card-body">
    <h1>Computational Graph Editor</h1> <br>
    <a href="./lib">Graph library</a>
    <p>Please upload your json graph file or create new graph. </p><br>
    <form action="/" method="POST" enctype="multipart/form-data">
      <input type="file"  class="form-control-file" name="yourfile" /><br/>
      <input type="submit" class="btn btn-primary" value="Upload graph" />
    </form>
    or
    <br/>
    <form action="/" method="POST" enctype="multipart/form-data">

    <br/>
      <input type="submit" class="btn btn-primary" value="New graph" />
    </form>
    <p><b>Editor usage:</b> <br>
    <span style="color:red">Red</span> nodes are the <span style="padding: 2px; border: 1px solid #b85450;background:#f8cecc;">input nodes</span>. <br>
    <span style="color:blue">Blue</span> nodes are the <span style="padding: 2px; border: 1px solid #b85450;background:#87CEEB;"> intermediary normal nodes. </span> <br>
    <span style="color:green">Green</span> nodes are the <span style="padding: 2px; border: 1px solid #b85450;background:#04ff00;">output nodes.</span> <br>
    <span style="color:olive">Yellow</span> nodes are the <span style="padding: 2px; border: 1px solid #b85450;background:#FFFF33;">compound nodes.</span> These represent the loaded graphs. <br>
    Use upper buttons to change type of the selected node. <br>
    Create edges by dragging from source node to target node. <br>
    Double click node properties to edit the property. <br>
    Drag node from left toolbar to add a new node. <br>
    </p>
    <h6>Made by Haktan Bilgehan Dilber for GTU Graduation Project Fall22</h6>
    </div>
    </div>
    """

    global lib = """
    <body style="background-color:lightgray;">
    <style>
    .center {
      margin: auto;
      width: 60%;
      border: 3px solid #73AD21;
      padding: 10px;
    }
    </style>
    <link rel="stylesheet" href="https://cdn.jsdelivr.net/npm/bootstrap@4.3.1/dist/css/bootstrap.min.css" integrity="sha384-ggOyR0iXCbMQv3Xipma34MD+dH/1fQ784/j6cY/iJTQUOhcWr7x9JvoRxT2MZw1T" crossorigin="anonymous">
    <div class="card" class="center" style="width: 30rem;text-align: center;margin: auto; padding-top: 50px;">
      <div class="card-body">
    <h1>Graph library</h1> <br>
    <p>This page contains the loaded graphs in the graph library and new graphs can be loaded from this page. If your graph has compound nodes make sure that used corresponding graphs are also loaded.</p><br>
    <form action="/lib" method="POST" enctype="multipart/form-data">
      <input type="file"  class="form-control-file" name="yourfile" /><br/>
      <input type="submit" class="btn btn-primary" value="Add to library" />
    </form>
    <br/>
    <form action="/lib" method="POST" enctype="multipart/form-data">
    </form>
    <h1>Loaded Graphs</h1> <br>

    """

    lock = ReentrantLock()

    global isFileUploaded = 0
    route("/") do
      html(form)
    end

    route("/lib") do
      dir = readdir(joinpath(ASSETS_DIR, "loaded"))   # alcyon integration: was CWD-relative
      toadd=""
      for elem in dir
        if !isdir(joinpath(ASSETS_DIR, "loaded", elem))   # alcyon integration: was CWD-relative
            toadd=toadd*elem*"<br>"
        end
      end
      toadd=toadd*"</div>
      </div>"
      html(lib*toadd)
    end
    route("/lib", method = POST) do
      cd(joinpath(ASSETS_DIR, "loaded")) do   # alcyon integration: was cd("loaded") ... cd("..")
      if infilespayload(:yourfile)
        write(filespayload(:yourfile))
      end
      end
      redirect("/lib")
    end

    route("/", method = POST) do
      Threads.lock(lock)
      if infilespayload(:yourfile)
        write(filespayload(:yourfile))
        open(filename(filespayload(:yourfile)), "r") do io
            S=read(io,String)
        end
        global cGraph = generate_graph(filename(filespayload(:yourfile)))
        global isFileUploaded=1
        Threads.unlock(lock)
      else
        global cGraph = generate_graph(joinpath(ASSETS_DIR, "empty.json"))   # alcyon integration: was CWD-relative
        global isFileUploaded=1
        Threads.unlock(lock)
      end
      redirect("/app")
    end


    route("/app") do
        html(editorString)
    end


    route("/xml",method = POST) do
      io = open("payload.txt","w") 
      graphstr =  string(jsonpayload()["mxGraphModel"])
      graphstr2 =  string(jsonpayload())
      write(io,graphstr)
      j = JSON.parse(graphstr)
      global cGraph=update_graph(j,cGraph)
      graph_to_code(cGraph)
      close(io)
    end


    route("/upload",method = POST) do
      if infilespayload(:yourfile)
        write(filespayload(:yourfile))
        open(filename(filespayload(:yourfile)), "r") do io
            S=read(io,String)
            print(S)
        end
        global cGraph = add_to_graph(filename(filespayload(:yourfile)),cGraph)
      end
    end


    route("/graph.json") do
        while isFileUploaded==0 
            Threads.lock(lock)
            Threads.unlock(lock)
            sleep(0.01)
        end
        graph_to_json(cGraph)
    end

    route("/export.json") do
      while isFileUploaded==0 
          Threads.lock(lock)
          Threads.unlock(lock)
          sleep(0.01)
      end
      a=""
      JSON.json(graph_to_file(cGraph))
    end


    route("/edges.json") do
        while isFileUploaded==0 
            Threads.lock(lock)
            Threads.unlock(lock)
            sleep(0.01)
        end
        graph_to_edges(cGraph)
    end
    route("/operations.json") do
      while isFileUploaded==0 
          Threads.lock(lock)
          Threads.unlock(lock)
          sleep(0.01)
      end
      graph_to_op(cGraph)
    end

    route("/library.json") do
      loaded_graphs(joinpath(ASSETS_DIR, "loaded"))   # alcyon integration: was CWD-relative
    
    end


    route("/code.py") do
      while isFileUploaded==0 
          Threads.lock(lock)
          Threads.unlock(lock)
          sleep(0.01)
      end
      graph_to_code(cGraph)
    end

    up(8008)
    readLine = ""
    while readLine !="stop"
        readLine = readline()
    end
  end

end # module AlcyonGenieExt
