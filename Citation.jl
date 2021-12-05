import Pkg
Pkg.add("HTTP", io = devnull)
Pkg.add("JSON", io = devnull)


module Citation

using HTTP
using JSON

function generate_bibfile(jl_file_names, output_file = "citation_output.bib", profiler_output = nothing)
    DBLP_query_link = "https://dblp.org/search/publ/api?format=json&q="
    DBLP_rec_link = "https://dblp.org/rec/"
    called_funcs = profiler_output == nothing ? nothing : parse_called_funcs(profiler_output)

    open(output_file, "w+") do out
        for file_n in jl_file_names
            parsed = parse_citations(file_n)
            # println(parsed)
            for p in parsed
                if called_funcs !== nothing && !haskey(called_funcs, p[1])
                    continue
                end
                if p[2][1] == "q"
                    res = HTTP.get(DBLP_query_link * replace(p[2][2], " " => "+"))
                    str = String(res.body)
                    json_str = JSON.parse(str)
                    if dblp_get_hitcount(json_str) == "0"
                        @warn "No result found with key: $(p[2][2])"
                    elseif dblp_get_hitcount(json_str) == "1"
                        println(out, dblp_get_bibfile(json_str, 1))
                    else
                        println("Choose a publication from below for the key: ", p[2][2])
                        dblp_print_titles(json_str)
                        input = readline()
                        choice = Base.parse(Int64, input)
                        println(out, dblp_get_bibfile(json_str, choice))
                    end
                else
                    println(out, String(HTTP.get(DBLP_rec_link * p[2][2] * ".bib").body))
                end

            end
        end
    end

end #generate_bibfile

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

function parse_citations(filename)
    lines = readlines(filename)
    citation_regex = r"#@cite[{(](.*)[)}]"
    func_regex = r"function\s*([a-zA-Z0-9_]*)\(.*\)"
    func_citation_pairs = Tuple{String,Tuple{String,String}}[]
    citation_key = nothing
    func_name = nothing
    m = nothing
    for line in lines
        line = lstrip(line)
        if (length(line) < 9)
            continue
        end
        if (m = match(citation_regex, line)) !== nothing
            citation_key = m.captures[1]
            citation_key = rstrip(lstrip(citation_key))
            citation_key = split(citation_key, ":")
            citation_key = (String(citation_key[1]), String(citation_key[2]))
            # println(citation_key)
        elseif citation_key !== nothing && (m = match(func_regex, line)) !== nothing
            func_name = filename * m.captures[1]
            # println("fn,ck:", func_name, ",", citation_key)
            if citation_key !== nothing
                push!(func_citation_pairs, (func_name, citation_key))
                citation_key = nothing
            end
        else
            continue
        end

    end
    return func_citation_pairs
end

function parse_called_funcs(filename)
    lines = readlines(filename)
    func_regex = r"@(?!Base)[^\/]*\/([^\s]*)\s*[0-9]*\s([^()\s]*)"
    func_dict = Dict{String,Bool}()
    m = nothing
    for line in lines
        if (m = match(func_regex, line)) !== nothing
            push!(func_dict, m.captures[1] * m.captures[2] => true)
        end
    end
    # println(func_dict)
    return func_dict
end

end #end of module