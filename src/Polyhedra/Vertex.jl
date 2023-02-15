struct Vertex{T}
     coordinates :: Array{T}
     dimension :: Int32

     function Vertex(coordinates::Array{T}) where {T}
          new{T}(coordinates,size(coordinates)[1])
     end

     function Vertex(coordinates::Vector{T}) where {T}
          new{T}(Array{T}(coordinates),size(coordinates)[1])
     end
 
end



