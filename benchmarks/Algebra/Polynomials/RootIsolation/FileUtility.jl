# h sabri, RootIsolation (https://github.com/hsabri75/rootisolation), graph/FileUtility.jl (the
# identical copy in julia/benchmark/ was merged into this one).
module FileUtility

function writeToFile(fileName:: String, data:: String)    
    file = open(fileName, "w")
    write(file, data)    
    close(file)
end

function readFromFile(fileName:: String):: String
    file = open(fileName, "r")
    readData = read(file,String)   
    close(file) 
    return readData
end
end