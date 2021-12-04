import Pkg
Pkg.add("HTTP",io=devnull)
Pkg.add("JSON",io=devnull)


module Citation

using HTTP
using JSON

struct 

function generate_bibfile(fileNames)
    output_file = "output.bib"
    DBLP_link = "https://dblp.org/search/publ/api?format=json&q="

    if length(fileNames) > 0
        open(output_file, "w+") do out
            for arg in fileNames
                open(arg) do in
                    parsed = parse_citations(in)
                    for p in parsed
                        res = HTTP.get(DBLP_link*replace(p[2]," "=>"+")) 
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
end #generate_bibfile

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

function parse_citations(file)
    lines = readlines(file)
    citation_regex = r"#@cite{(.*)}"
    func_regex = r"function\s*([a-zA-Z0-9]*)\(.*\)"
    func_citation_pairs = Tuple{String,String}[]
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
        elseif (m = match(func_regex, line)) !== nothing
            func_name = m.captures[1]
            println("fn,ck:", func_name, ",", citation_key)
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

function parse_compiled_funcs(file)
    lines = readlines(file)
    func_regex = r"typeof\((?!Base)([a-zA-Z0-9]*\.[a-zA-Z0-9]*)*\)"
    func_dict = Dict{String,Bool}()
    m = nothing
    for line in lines
        if (m = match(func_regex,line)) !== nothing
            push!(func_dict,m.captures[1] => true)
        end
    end
    # println(func_dict)
    return func_dict
end

end #end of module