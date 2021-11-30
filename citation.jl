include("Parser.jl")
using .Parser

import Pkg
Pkg.add("HTTP",io=devnull)
Pkg.add("JSON",io=devnull)


using HTTP
using JSON

function dblp_get_hitcount(json_str)
    return json_str["result"]["hits"]["@total"]
end

function dblp_get_bibfile(json_str,index)
    bib = HTTP.get(json_str["result"]["hits"]["hit"][index]["info"]["url"]*".bib")
    return String(bib.body)
end

function dblp_print_titles(json_str)
    max_print = 10
    hitcount = Base.parse(Int64,dblp_get_hitcount(json_str))
    for i=1:min(max_print, hitcount)
        hit = json_str["result"]["hits"]["hit"][i]
        println(i,": ",hit["info"]["title"])
    end
end

let
    input_bib = ""
    output_file = "output.bib"
    database_link = "https://dblp.org/search/publ/api?format=json&q="


    if length(ARGS) > 0
        open(output_file, "w+") do out
            for arg in ARGS
                open(arg) do in
                    parsed = Parser.parse(in)
                    for p in parsed
                        res = HTTP.get(database_link* replace(p[2]," "=>"+"))
                        str = String(res.body)
                        json_str = JSON.parse(str)
                        if dblp_get_hitcount(json_str) == "0"
                            @warn "No result found with key: $(p[2])"
                        elseif dblp_get_hitcount(json_str) == "1"
                            println(out, dblp_get_bibfile(json_str,1)) 
                        else
                            println("Choose a publication from below for the key: ",p[2])
                            dblp_print_titles(json_str)
                            input = readline()
                            choice = Base.parse(Int64,input)
                            println(out, dblp_get_bibfile(json_str,choice)) 
                        end 
                    end
                end
            end
        end
    end
end

