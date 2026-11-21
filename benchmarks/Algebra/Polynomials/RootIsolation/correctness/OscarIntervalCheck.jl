# h sabri, RootIsolation (https://github.com/hsabri75/rootisolation),
# julia/benchmark/correctness/OscarIntervalCheck.jl.
module OscarInterval
using Polynomials
using StringBuilders

import alcyon; const PolynomialUtility = alcyon.Algebra.Polynomials.RootIsolation.PolynomialUtility  # consolidation step 2: was include("../../src/PolynomialUtility/PolynomialUtility.jl")


function compare(oscarRoot, border)
    rat = border // 1
    if (rat == 1 // 0)
        return -1
    elseif (rat == -1 // 0)
        return 1
    else
        den = denominator(rat)
        num = numerator(rat)
        res = oscarRoot * den - num
        if (res > 0)
            return 1
        elseif (res < 0)
            return -1
        else
            return 0
        end
    end
end

function isInInterval(root, interval)
    if (interval[1] == interval[2])
        return (compare(root, interval[1]) == 0)
    elseif (interval[1] < interval[2])
        return compare(root, interval[1]) == 1 && compare(root, interval[2]) == -1
    else
        return compare(root, interval[2]) == 1 && compare(root, interval[1]) == -1
    end
end


function checkOscarRoots(oscarRoots, intervals)
    sb = StringBuilder()
    countOfRoots = zeros(lastindex(intervals))
    for root in oscarRoots
        if isreal(root)
            rootFound = false
            j = 1
            while (j <= length(intervals))
                if (isInInterval(root, intervals[j]))
                    countOfRoots[j] = countOfRoots[j] + 1
                    rootFound = true
                    #append!(sb, "$root in ($(intervals[j][1]), $(intervals[j][2]))\n" )
                    #append!(sb, string(root," " ,PolynomialWithRoots.rootToString(item) ," in (", intervals[j][1]," , ",intervals[j][2],")\n") )
                end
                rootFound && break
                j = j + 1
            end
            if (!rootFound)
                #append!(sb, string("not found root: $root", root," " ,PolynomialWithRoots.rootToString(item),"\n") )
                #append!(sb, string("not found root: ", root," " ,PolynomialWithRoots.rootToString(item),"\n") )
                return false, String(sb)
            end
        end
    end
    for i = 1:lastindex(countOfRoots)
        if (countOfRoots[i] != 1)
            append!(sb, string("in interval ", intervals[i], " there are ", countOfRoots[i], " roots\n"))
            return false, String(sb)
        end
    end
    return true, String(sb)
end

"""
Checks whether oscar roots are compatible with intervals
"""
function checkRootsCorrect(polynom, oscarRoots, intervals)

    if (!areIntervalsSorted(intervals))
        println("Not sorted intervals: ", intervals)
        return false
    end
    result = checkOscarRoots(oscarRoots, intervals)
    if (!result[1])
        println("polynom: ", polynom)
        println("roots: ", oscarRoots)
        println("intervals: ", intervals)
        println(result[2])
        return false
    end
    return true
end
"""
Checks whether intervals are sorted 
"""
function areIntervalsSorted(intervals)
    length(intervals) <= 1 && (return true)
    for i = 1:length(intervals)-1
        if (intervals[i][2] < intervals[i][1] || intervals[i+1][1] < intervals[i][2])
            return false
        end
    end
    return intervals[lastindex(intervals)][1] <= intervals[lastindex(intervals)][2]
end


end