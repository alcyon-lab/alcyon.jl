include("Parser.jl")
using .Parser

input_bib = ""
output_file = "output.txt"

if(length(ARGS)>0)
    open(output_file,"w+") do out
        for arg in ARGS
            open(arg) do in
            parsed = Parser.parse(in)
            for p in parsed
                println(out,p)
            end
            end
        end
    end
end

