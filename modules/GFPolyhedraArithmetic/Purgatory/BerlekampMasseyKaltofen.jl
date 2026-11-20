#Berlekamp Massey Algorithm Kaltofen's Version
#Find The Minimal Polynomial Of Linear Reccurent Sequence
#Fibonacci [0, 1, 1, 2, 3, 5, 8, 13, 21, 34, 55, 89]
#Example values [313, 4194466, 68719477428, 1125899906845996, 18446744073709568568, 302231454903657293762476, 4951760157141521099596934208, 81129638414606681695789007377156] 
#Example Polynomial p^4 - 16396*p^3 + 196649*p^2 - 671774*p + 491520

function BerlekampMassey(Values)
    t=length(Values)
    Values=BigInt.(Values)
    L_prev = zeros(Rational{BigInt}, t + 1)
    B_prev= zeros(Rational{BigInt}, t + 1)
    L_prev[t+1]=1
    deg_prev=0
    D=1
    println("enter loop")
    for r in 1:t
        println("WE ARE AT STEP ",r)
        D_cur=Values[r]
        if r>1 && deg_prev>0
            D_cur+=sum(L_prev[t+1-i]*Values[r-i] for i in 1:deg_prev)
        end
        println("The current discrepency is: ",D_cur)
        if D_cur==0
            L_cur=copy(L_prev)
            println("The updated L is: ",L_cur)
            B_shifted = vcat(B_prev[2:end],0)
            B_cur=copy(B_shifted)
            println("The updated B is: ",B_cur)
            deg_cur=deg_prev
            println("The updated degree is: ",deg_cur)
        elseif D_cur!=0 && 2*deg_prev<r
            println("Case 2deg<r")
            B_cur=copy(L_prev)
            println("The updated B is: ",B_cur)
            B_shifted = vcat(B_prev[2:end],0)
            L_cur=L_prev-((D_cur//D)*B_shifted)
            println("The updated L is: ",L_cur)
            deg_cur=r-deg_prev
            println("The updated degree is: ",deg_cur)
            D=D_cur
        elseif D_cur!=0 && 2*deg_prev>=r
            println("Case 2deg>=r")
            B_shifted = vcat(B_prev[2:end],0)
            L_cur=L_prev-((D_cur//D)*B_shifted)
            println("The updated L is: ",L_cur)
            B_cur=copy(B_shifted)
            println("The updated B is: ",B_cur)
            deg_cur=deg_prev
            println("The updated degree is: ",deg_cur)
        end
        B_prev=B_cur
        L_prev=L_cur
        deg_prev=deg_cur
    end
    index_=findfirst(!iszero,L_prev)
    return L_prev[index_:end]
end

#println(BerlekampMassey([0,1,1,2]))
println(BerlekampMassey([313, 4194466, 68719477428, 1125899906845996, 18446744073709568568, 302231454903657293762476, 4951760157141521099596934208, 81129638414606681695789007377156]))
#println(BerlekampMassey([313, 4194466, 68719477428, 1125899906845996, 18446744073709568568, 302231454903657293762476, 4951760157141521099596934208, 81129638414606681695789007377156, 1329227995784915872903807060291789848, 21778071482940061661655974875633224439036]))