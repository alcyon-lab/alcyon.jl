using SmithNormalForm

vec = [4//1 1//1 7//1; -1//1 -1//1 -1//1; 0//1 0//1 -3//1]

SmithNormalForm.smith(vec) # throws error

# ---------------------------------------------------------

using POGA

A = Matrix{Number}([7 1 1; 1 2 2; 1 1 2]);
b = Vector{Number}([10, 10, 10]);

c, f, r = PolyhedralOmega(A, b); # throws error on EnumerateFundamentalParallelepiped
# The cone that causes error is
cone = Cone{Number}([[2, 0, -1], [1, -13, 6], [1, 0, -7]], [10 // 13, 0, 60 // 13], [false, true, true]);
EnumerateFundamentalParallelepiped(cone)

