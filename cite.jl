include("Citation.jl")
import .Citation
using ArgParse

function parse_commandline()
    s = ArgParseSettings()

    @add_arg_table! s begin
        "--o"
            help = "Output file"
            arg_type = String
        "--p"
            help = "Profiler output"
            arg_type = String
        "files"
            help = "Relative path to source codes"
            arg_type = String
            action = :store_arg
            nargs = '*'
            required = true
    end

    return parse_args(s)
end

function main()
    parsed_args = parse_commandline()
    Citation.generate_bibfile(parsed_args["files"],parsed_args["o"],parsed_args["p"])
end

main()