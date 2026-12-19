# Writes the saved output and the data of the tutorial figures:
#   tutorials/results/ising2d_output.txt
#   tutorials/results/hist_abs_m.csv          histogram of |m| with block bootstrap errors
#   tutorials/results/binder_replicas.csv     bootstrap replicas of the Binder ratio
# The figures are drawn from the CSV files by tutorials/plot_tutorial_figures.py.
include(joinpath(@__DIR__, "ising2d_bootstrap.jl"))
using .Ising2DBootstrapTutorial
using BlockBoots
using Random

outdir = joinpath(@__DIR__, "results")
mkpath(outdir)

measurements = run_ising2d()
analysis = analyze_measurements(measurements)
open(io -> write_summary(io, measurements, analysis), joinpath(outdir, "ising2d_output.txt"), "w")

h = analysis.histogram
open(joinpath(outdir, "hist_abs_m.csv"), "w") do io
    println(io, "left,right,center,value,error")
    for i in eachindex(h.values)
        println(io, join((h.edges[i], h.edges[i+1], h.centers[i], h.values[i], h.errors[i]), ","))
    end
end

rep = bs_replicas(measurements.magnetizations, "binder"; block=analysis.block_size, nboot=2000, rng=Xoshiro(2))
open(joinpath(outdir, "binder_replicas.csv"), "w") do io
    println(io, "central,", rep.central)
    println(io, "replica")
    foreach(r -> println(io, r), rep.replicas)
end
println("wrote ", outdir)
