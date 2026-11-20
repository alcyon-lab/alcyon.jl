using Primes
using Nemo
using LinearAlgebraX

function rankNM(A)

    m=maximum(A)
    println(m)
    n=max(size(A,1),size(A,2))
    pr=n*log(n*m)
    P=[nextprime(13,i) for i in 1:Int(ceil(pr))]
    LAXr=LinearAlgebraX.rankx(A)
    LAXd=LinearAlgebraX.detx(A)
    println("The LAX rank is: ",LAXr)
    println("The LAX determinant is: ",LAXd)
    r=0
    for p in P
        Fp = GF(p)
        NM=mod.(A,p)
        M = matrix(Fp, A) 
        r_temp=Nemo.rank(M)
        if r_temp>r
            println(p)
            println("The determinant is: ",det(NM))
            println("The modular determinant is: ",det(M))
            println(r_temp)
            println(M)
            r=r_temp
        end  
    end
    return r
end

function rankM(A)
    B=matrix(Nemo.ZZ,size(A,1),size(A,2),A)
    println(Nemo.rank(B))
    println(typeof(B))
    m=maximum(A)
    n=max(size(A,1),size(A,2))
    pr=n*log(n*m)
    P=[nextprime(13,i) for i in 1:Int(ceil(pr))]
   # println(P)
    r=0
    for p in P
        M=mod.(A,p)
        r_temp=rank(M)
        print("_",det(M),"_")
        print(r_temp)
        if r_temp>r
            r=r_temp
        end  
    end

    return r
end

function rankLA(A)
  #  B=matrix(Nemo.ZZ,size(A,1),size(A,2),A)
    println(LinearAlgebraX.rankx(A))
  #  println(typeof(B))
    m=maximum(A)
    n=max(size(A,1),size(A,2))
    pr=n*log(n*m)
    P=[nextprime(13,i) for i in 1:Int(ceil(pr))]
   # println(P)
    r=0
    for p in P
        M=mod.(A,p)
        r_temp=LinearAlgebraX.rankx(M)
     #   println(M)
        if r_temp>r
        println(M)

            r=r_temp
        end  
    end

    return r
end