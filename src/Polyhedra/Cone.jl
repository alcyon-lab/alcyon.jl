abstract type ConeProperty end 
abstract type simplicial <: ConeProperty end 
abstract type pointed <: ConeProperty end 
abstract type fulldimensional <: ConeProperty end 

struct Cone{numberType} <: AbstractPolyhedron
    apex :: Union{Vertex{numberType},Nothing} #Vrep
    rays :: Union{Array{Ray{numberType}},Nothing} #Vrep
    openess :: Union{Vector{Bool},Nothing} # only valid if simplicial #Vrep
    A :: Union{Nothing, Array{numberType,2}} # Hrep
    b :: Union{Nothing, Array{numberType,1}} # Hrep
    e :: Union{Nothing, Array{Bool,1}} # Hrep

    # Properties
    dim :: Union{Nothing,Int32} # dimension
    properties::Union{Nothing,Array{ConeProperty}}

     # Extra
    sign::  Union{Nothing, Bool}  # true means positive
    
    # Computed quantities
    FP :: Union{Nothing,Array{Array{Int64,1},1}}
    det :: Union{Nothing,BigInt}
    adim:: Union{Nothing,Int64}

    #function Cone(rays::Array{Ray{numberType}}, apex::Vertex{numberType}, openess::Vector{Bool}; dim=Nothing, properties=Nothing, sign=true,  FP=Nothing, det=Nothing) where {numberType}
    #    new{numberType}( apex, [primitive(ray) for ray in rays],openess, dim, properties, sign, FP, det,size(apex)[1])
    #end


    function Cone(rays::Vector{Vector{numberType}}, apex::Vector{numberType}, openess::Vector{Bool}) where {numberType}
        new{numberType}(Vertex(apex), [primitive(Ray(ray)) for ray in rays], openess)
    end

  
    function Cone(A::Array{numberType,2}, b::Vector{numberType}; e::Vector{Bool}=Nothing) where {numberType}
        println("in cone hrep")
        if e==Nothing
            e =  [ true for i in 1::size(b)[1]]
        end 
        new{numberType}(Nothing, Nothing, Nothing, A, b, e)
    end    
end

"""
 ```julia
 function isforward(cone::Cone)
```

***description of function isforward***

works

``
A = \\frac{\\pi r^2}{2} \\newline
\\qquad = \\frac{1}{2} \\pi r^2
``

works

The cost was \\\$1.

works

```math 
\\begin{aligned}
\\nabla\\cdot\\mathbf{E}  &= 4 \\pi \\rho \\\\
\\nabla\\cdot\\mathbf{B}  &= 0 \\\\
\\nabla\\times\\mathbf{E} &= - \\frac{1}{c} \\frac{\\partial\\mathbf{B}}{\\partial t} \\\\
\\nabla\\times\\mathbf{B} &= - \\frac{1}{c} \\left(4 \\pi \\mathbf{J} + \\frac{\\partial\\mathbf{E}}{\\partial t} \\right)
\\end{aligned}
```

``\\LaTeX``

``
\\usepackage{tikz}\\begin{tikzpicture}
\\draw[gray, thick] (-1,2) -- (2,-4);
\\end{tikzpicture}
``

``LaTeX
\\usepackage{tikz}
\\begin{figure}[h!]
  \\begin{center}
    \\begin{tikzpicture}
    \\draw [red,dashed] (-2.5,2.5) rectangle (-1.5,1.5) node [black,below] {Start};
      \\draw [thick] (-2,2)
      to [out=10,in=190] (2,2)
      to [out=10,in=90] (6,0) 
      to [out=-90,in=30] (-2,-2);    
      \\draw [fill] (5,0.1) rectangle (7,-0.1) node [black,right] {Obstacle};
      \\draw [red,fill] (-2,-2) circle [radius=0.2] node [black,below=4] {Point of interest};
      \\end{tikzpicture}
      \\caption{Example graphic made with tikz.}
      \\end{center}
\\end{figure}
``

works

``
\\nabla\\cdot\\mathbf{E} = 4 \\pi \\rho \\newline
\\nabla\\cdot\\mathbf{B} = 0 \\newline
\\nabla\\times\\mathbf{E} = - \\frac{1}{c} \\frac{\\partial\\mathbf{B}}{\\partial t} \\newline
\\nabla\\times\\mathbf{B} = - \\frac{1}{c} \\left(4 \\pi \\mathbf{J} + \\frac{\\partial\\mathbf{E}}{\\partial t} \\right)
``

"""
function isforward(cone::Cone)
    for ray in cone.rays
        if !forward(ray) 
            return false
        end
    end
    return true
end

"""
 ```julia
 function addtest(a,b)
```

test

 ```jldoctest
a = 2
b = 1
a-b

# output

1
```

"""
function addtest(a,b)
    a-b
end

"""
 ```julia
 function flip!(cone::Cone)
```

***description of function flip!***
"""
function flip!(cone::Cone)
    sign::Bool = true
    for i in 1:size(cone.rays)[1]
        if !forward(cone.rays[i]) 
            # change direction 
            flip(cone.rays[i])
            # change openess
            cone.openess[i]=!cone.openess[i]
            # change sign   
            sign = !sign  
        end     
    end
    cone.sign = cone.sign || sign
end