FileUtility.jl:
    Utility file used by other files.

DataPrepare.jl:
    It takes necessary data from julia results (in /data/juliadata folder) and writes to /data/plot-data.json.
    Then it adds sage results (in /data/sagedata folder) and writes to /data/comb2.json.

Plotter.jl:
    It prepares totally 120 2d and 3d plots in /out/fig folder.

Chart.jl:
    It prepares charts (bound effect, int coefficient etc.) in /out/chart folder.

Note: 
All julia files are tested.

