using BenchmarkTools
using Plots

res = BenchmarkTools.load("dataset/res.json")
r = res[1]
vi = []
si = []
vr = []
sr = []
vir = []
sir = []

x = []
for i=10:20
    push!(x, i)
    push!(vi, time(median(r["int"]["$(i)v"])))
    push!(si, time(median(r["int"]["$(i)s"])))

    push!(vr, time(median(r["rat"]["$(i)v"])))
    push!(sr, time(median(r["rat"]["$(i)s"])))

    push!(vir, time(median(r["irr"]["$(i)v"])))
    push!(sir, time(median(r["irr"]["$(i)s"])))
end
plot(x, vi, title="Random Roots", xlabel= "degree", ylabel="time(ns)", label = "Vincent Integer")
plot!(x, vr, label = "Vincent Rational")
plot!(x, vir, label = "Vincent Irrational")
plot!(x, si, label = "Sturm Integer")
plot!(x, sr, label = "Sturm Rational")
plot!(x, sir, label = "Sturm Irrational")
savefig("pAll.png")

plot(x, vi, title="Random Roots (Vincent)", xlabel= "degree", ylabel="time(ns)", label = "Integer")
plot!(x, vr, label = "Rational")
plot!(x, vir, label = "Irrational")
savefig("pVincent.png")

plot(x, si, title="Random Roots (Sturm)", xlabel= "degree", ylabel="time(ns)", label = "Integer")
plot!(x, sr, label = "Rational")
plot!(x, sir, label = "Irrational")
savefig("pSturm.png")

plot(x, vi, title="Random Roots Integer", xlabel= "degree", ylabel="time(ns)", label = "Vincent")
plot!(x, si, label = "Sturm")
savefig("pInt.png")

plot(x, vr, title="Random Roots Rational", xlabel= "degree", ylabel="time(ns)", label = "Vincent")
plot!(x, sr, label = "Sturm")
savefig("pRat.png")

plot(x, vir, title="Random Roots Irrational", xlabel= "degree", ylabel="time(ns)", label = "Vincent")
plot!(x, sir, label = "Sturm")
savefig("pIrr.png")