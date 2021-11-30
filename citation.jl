include("Parser.jl")
using .Parser

import Pkg
Pkg.add("HTTP",io=devnull)
Pkg.add("JSON",io=devnull)


using HTTP
using JSON

let
    input_bib = ""
    output_file = "output.txt"
    database_link = "https://dblp.org/search/publ/api?format=json&q="


    if length(ARGS) > 0
        open(output_file, "w+") do out
            for arg in ARGS
                open(arg) do in
                    parsed = Parser.parse(in)
                    for p in parsed
                        res = HTTP.get(database_link * p[2])
                        str = String(res.body)
                        json_str = JSON.parse(str)
                        if json_str["result"]["hits"]["@total"] == "0"
                            @warn "No result found with key: $(p[2])"
                        elseif json_str["result"]["hits"]["@total"] == "1"
                            bib = HTTP.get(json_str["result"]["hits"]["hit"][1]["info"]["url"]*".bib")
                            println(out, String(bib.body)) 
                        else
                            println("Choose a publication from below for the key: ",p[2])
                            i = 1
                            for  hit in json_str["result"]["hits"]["hit"]
                                println(i,": ",hit["info"]["title"])
                                i += 1
                            end
                            input = readline()
                            choice = Base.parse(Int64,input)
                            bib = HTTP.get(json_str["result"]["hits"]["hit"][choice]["info"]["url"]*".bib")
                            println(out, String(bib.body)) 
                        end 
                    end
                end
            end
        end
    end
end

