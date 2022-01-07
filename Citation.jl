import Pkg
Pkg.add("HTTP", io = devnull)
Pkg.add("JSON", io = devnull)

module Citation

using HTTP
using JSON
using Profile
__citation_flag = false
__citation_list = Dict{String,String}()
const __DBLP_query_link = "https://dblp.org/search/publ/api?format=json&q="
const __DBLP_rec_link = "https://dblp.org/rec/"
const __citation_regex = r"@cite[(\"]+([^\"]*)[\")]*"

macro cite(str::String)
    if __citation_flag
        :(push!(__citation_list, $str => true))
    end
end

function enable_citations()
    __citation_flag = true
end

function disable_citations()
    __citation_flag = false
end

function export_citations(out::IO)
    for (key, v) in __citation_list
        print(out, find_citation(key))
    end
end

function find_citation(citation::String)
    # trimmed_cit = String(strip(citation))
    println("find:$citation")
    split_cit = split(citation, ":", limit = 2)
    bib = nothing
    if length(split_cit) == 1
        bibkey = dblp_query(citation)
        __citation_list[citation] = "DBLP:" * bibkey
        bib = dblp_bib_record(bibkey)
    elseif split_cit[1] == "DBLP"
        bib = dblp_bib_record(String(split_cit[2]))
    else
    end
    return bib
end

function json_get_bibkey(json_str, index::Int64)
    return json_str["result"]["hits"]["hit"][index]["info"]["key"]
end

function dblp_query(query_key::String)
    res = HTTP.get(__DBLP_query_link * replace(query_key, " " => "+"))
    json_str = JSON.parse(String(res.body))
    bibkey = nothing
    if dblp_get_hitcount(json_str) == "0"
        @warn "No result found with key: $(citation)"
    elseif dblp_get_hitcount(json_str) == "1"
        bibkey = json_get_bibkey(json_str, 1)
    else
        println("Choose a publication from below for the key: ", query_key)
        dblp_print_titles(json_str)
        input = readline()
        choice = Base.parse(Int64, input)
        bibkey = json_get_bibkey(json_str, choice)
    end
    return bibkey
end

function dblp_bib_record(record_key::String)
    if record_key === nothing
        return nothing
    end
    res = HTTP.get(__DBLP_rec_link * record_key * ".bib")
    return String(res.body)
end

function dblp_get_hitcount(json_str)
    return json_str["result"]["hits"]["@total"]
end

function dblp_get_bibfile(json_str, index)
    bib = HTTP.get(json_str["result"]["hits"]["hit"][index]["info"]["url"] * ".bib")
    return String(bib.body)
end

function dblp_print_titles(json_str)
    max_print = 10
    hitcount = Base.parse(Int64, dblp_get_hitcount(json_str))
    for i = 1:min(max_print, hitcount)
        hit = json_str["result"]["hits"]["hit"][i]
        println(i, ": ", hit["info"]["title"])
    end
end

function cite_from_file(filename::String)
    lines = readlines(filename)
    for line in lines
        if (m = match(__citation_regex, line)) !== nothing
            push!(__citation_list, m.captures[1] => "")
        end
    end
end

function replace_queries(filename::String)
    lines = readlines(filename)
    split_name = splitext(filename)
    output_file = split_name[1] * "_cited" * split_name[2]
    open(output_file, "w") do out
    for line in lines
            if (m = match(__citation_regex, line)) !== nothing
                key = __citation_list[m[1]]
                if key !== ""
                    line = replace(line, __citation_regex => "@cite(\"$key\")")
                end
            end
            println(out, line)
        end
    end
end
end #end of module