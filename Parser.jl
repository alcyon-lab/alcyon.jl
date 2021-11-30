module Parser
export parse

function parse(file)
    lines = readlines(file)
    cits = Tuple{String,String}[]
    citations = nothing
    func = nothing
    for line in lines
        line = lstrip(line)
        if(length(line)<9) continue end

        if (line[1:7] == "#@cite{")
            closing_br = findfirst("}", line)
            citations = SubString(line, 8, first(closing_br)-1)
            citations = lstrip(citations)
            citations = rstrip(citations)
        elseif (line[1:8] == "function" && citations !== nothing)
            func = SubString(line, 9,first(findfirst("(",line))-1)
            func = lstrip(func)
            push!(cits,(func,citations))
            citations = nothing
        else continue
        end

    end
    return cits
end

end