using Test
using Polynomials

include("../src/DataSet/DataSet.jl")

testSet = DataSet.getSet(10,10,10,10,1,DataSet.rootedPoly)

include("../src/File/FileUtility.jl")

FileUtility.writeToFile("dataset/testWrite.txt", testSet.sSet)
read = FileUtility.readFromFile("dataset/testWrite.txt")
@test read == testSet.sSet

