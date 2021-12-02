module Parser
export parse

function parse(file)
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

end