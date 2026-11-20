#mycommand = `echo hello`
println("started")
comm = `mpsolve rootisolation/p1.pol`
println("mid")
run(comm)
println("finished")